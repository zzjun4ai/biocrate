#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <string.h>

static int space(unsigned char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\n';
}


/* Loop columns are available for the full parser or a projected reader. */
static int trailing_space(unsigned char c) {
    return space(c) || c == 11 || c == 12 || (c >= 28 && c <= 31);
}

typedef struct {
    PyObject *prefixes;
    PyObject *output;
    PyObject *columns;
    PyObject *key;
    Py_ssize_t column;
    int loop;
    int has_rows;
    int seen;
} CifProjection;

static int keep_column(PyObject *prefixes, const char *name, Py_ssize_t length) {
    for (Py_ssize_t i = 0; i < PyTuple_GET_SIZE(prefixes); ++i) {
        PyObject *prefix = PyTuple_GET_ITEM(prefixes, i);
        Py_ssize_t size = PyUnicode_GET_LENGTH(prefix);
        const char *start = (const char *)PyUnicode_1BYTE_DATA(prefix);
        if (length >= size && (length == size || (size && start[size - 1] == '.')) &&
            !memcmp(start, name, size)) return 1;
    }
    return 0;
}

static int loop_keyword(const char *token, Py_ssize_t length) {
    return length == 5 && (token[0] | 32) == 'l' && (token[1] | 32) == 'o' &&
           (token[2] | 32) == 'o' && (token[3] | 32) == 'p' && token[4] == '_';
}

/* Returns 1 on success, 0 to use Biopython, or -1 on allocation failure. */
static int cif_column_token(CifProjection *state, const char *token, Py_ssize_t length) {
    if (!state->seen) {
        state->seen = 1;
        if (length < 5 || memcmp(token, "data_", 5)) return 0;
        return 1;
    }
    if (loop_keyword(token, length)) {
        if (state->key || (state->loop && state->column)) return 0;
        Py_CLEAR(state->columns);
        state->columns = PyList_New(0);
        if (!state->columns) return -1;
        state->loop = 1;
        state->has_rows = 0;
        return 1;
    }
    if (state->loop) {
        if (!state->column && length && token[0] == '_') {
            if (state->has_rows) {
                state->loop = 0;
                Py_CLEAR(state->columns);
            } else {
                PyObject *values = Py_None;
                Py_INCREF(values);
                if (keep_column(state->prefixes, token, length)) {
                    PyObject *name = PyUnicode_FromStringAndSize(token, length);
                    if (!name) { Py_DECREF(values); return -1; }
                    int duplicate = PyDict_Contains(state->output, name);
                    if (duplicate) {
                        Py_DECREF(name);
                        Py_DECREF(values);
                        return duplicate < 0 ? -1 : 0;
                    }
                    Py_DECREF(values);
                    values = PyList_New(0);
                    int status = values ? PyDict_SetItem(state->output, name, values) : -1;
                    Py_DECREF(name);
                    if (status < 0) { Py_XDECREF(values); return -1; }
                }
                int status = PyList_Append(state->columns, values);
                Py_DECREF(values);
                return status < 0 ? -1 : 1;
            }
        } else {
            Py_ssize_t width = PyList_GET_SIZE(state->columns);
            if (!width) return 0;
            PyObject *values = PyList_GET_ITEM(state->columns, state->column);
            if (values != Py_None) {
                PyObject *value = PyUnicode_FromStringAndSize(token, length);
                if (!value) return -1;
                int status = PyList_Append(values, value);
                Py_DECREF(value);
                if (status < 0) return -1;
            }
            state->has_rows = 1;
            ++state->column;
            if (state->column == width) state->column = 0;
            return 1;
        }
    }
    if (!state->key) {
        if (!length || token[0] != '_') return 0;
        state->key = keep_column(state->prefixes, token, length)
                     ? PyUnicode_FromStringAndSize(token, length) : Py_NewRef(Py_None);
        return state->key ? 1 : -1;
    }
    if (state->key != Py_None) {
        PyObject *values = Py_BuildValue("[s#]", token, length);
        if (!values) return -1;
        int status = PyDict_SetItem(state->output, state->key, values);
        Py_DECREF(values);
        if (status < 0) return -1;
    }
    Py_CLEAR(state->key);
    return 1;
}

/* Ordinary CIF 1.1 tokens. Semicolon blocks strip trailing whitespace only. */
static PyObject *scan_cif(PyObject *text, PyObject *prefixes) {
    if (!PyUnicode_Check(text) || !PyUnicode_IS_ASCII(text)) Py_RETURN_NOTIMPLEMENTED;
    const char *s = (const char *)PyUnicode_1BYTE_DATA(text);
    const char *end = s + PyUnicode_GET_LENGTH(text), *p = s, *nl = s;
    CifProjection project = {0};
    project.prefixes = prefixes;
    if (prefixes) {
        for (Py_ssize_t i = 0; i < PyTuple_GET_SIZE(prefixes); ++i) {
            PyObject *name = PyTuple_GET_ITEM(prefixes, i);
            if (!PyUnicode_Check(name) || !PyUnicode_IS_ASCII(name)) Py_RETURN_NOTIMPLEMENTED;
        }
    }
    PyObject *output = prefixes ? PyDict_New() : PyList_New(0);
    if (!output) return NULL;
    project.output = output;
    while (p < end) {
        if (space(*p)) { ++p; continue; }
        if (p >= nl) {
            nl = memchr(p, '\n', end - p);
            if (!nl) nl = end;
        }
        if (*p == '#') { p = nl; continue; }
        const char *start = p, *stop;
        char *block = NULL;
        if (*p == ';' && (p == s || p[-1] == '\n')) {
            const char *closing = strstr(p, "\n;");
            if (!closing) goto fallback;
            block = PyMem_Malloc(closing - p + 1);
            if (!block) { PyErr_NoMemory(); goto error; }
            char *out = block;
            ++p;
            for (;;) {
                stop = nl;
                while (stop > p && trailing_space((unsigned char)stop[-1])) --stop;
                memcpy(out, p, stop - p);
                out += stop - p;
                if (nl == end || nl + 1 == end) {
                    PyMem_Free(block);
                    goto fallback;
                }
                p = nl + 1;
                if (*p == ';') break;
                *out++ = '\n';
                nl = memchr(p, '\n', end - p);
                if (!nl) nl = end;
            }
            ++p;
            if (p < end && !space(*p)) { PyMem_Free(block); goto fallback; }
            nl = p;
            start = block;
            stop = out;
        } else if (*p == '\'' || *p == '"') {
            char quote = *p++;
            start = p;
            while (p < nl && !(*p == quote && (p + 1 == end || space(p[1])))) ++p;
            if (p == nl) goto fallback;
            stop = p++;
        } else {
            while (p < nl && !space(*p)) {
                unsigned char c = (unsigned char)*p;
                if (c < ' ' || c == 127) goto fallback;
                ++p;
            }
            stop = p;
        }
        int status;
        if (prefixes) {
            status = cif_column_token(&project, start, stop - start);
        } else {
            PyObject *value = PyUnicode_FromStringAndSize(start, stop - start);
            status = value ? PyList_Append(output, value) : -1;
            Py_XDECREF(value);
            if (status == 0) status = 1;
        }
        PyMem_Free(block);
        if (status < 0) goto error;
        if (!status) goto fallback;
    }
    if (prefixes ? (!project.seen || project.key || project.column) : !PyList_GET_SIZE(output)) goto fallback;
    Py_XDECREF(project.columns);
    return output;
fallback:
    Py_DECREF(output);
    Py_XDECREF(project.columns);
    Py_XDECREF(project.key);
    Py_RETURN_NOTIMPLEMENTED;
error:
    Py_DECREF(output);
    Py_XDECREF(project.columns);
    Py_XDECREF(project.key);
    return NULL;
}

PyObject *cif_tokens(PyObject *self, PyObject *text) {
    return scan_cif(text, NULL);
}

PyObject *cif_columns(PyObject *self, PyObject *args) {
    PyObject *text, *prefixes;
    if (!PyArg_ParseTuple(args, "UO!", &text, &PyTuple_Type, &prefixes)) return NULL;
    return scan_cif(text, prefixes);
}

static int decimal(const char *s, int n, double *out, int integer) {
    const char *end = s + n;
    while (s < end && *s == ' ') ++s;
    int negative = s < end && *s == '-';
    if (s < end && (*s == '-' || *s == '+')) ++s;
    int seen = 0, dot = 0;
    double v = 0, scale = 1;
    for (; s < end && *s != ' '; ++s) {
        if (*s == '.' && !dot && !integer) { dot = 1; continue; }
        if (*s < '0' || *s > '9') return 0;
        seen = 1;
        v = 10 * v + (*s - '0');
        if (dot) scale *= 10;
    }
    while (s < end && *s == ' ') ++s;
    *out = (negative ? -v : v) / scale;
    return seen && s == end;
}

static PyObject *field(const char *s, int n) {
    while (n && *s == ' ') { ++s; --n; }
    while (n && s[n - 1] == ' ') --n;
    return PyUnicode_FromStringAndSize(s, n);
}

/* Decode fixed-width atom records and conventional MODEL/ENDMDL blocks. */
PyObject *pdb_atoms(PyObject *self, PyObject *lines) {
    if (!PyList_Check(lines)) Py_RETURN_NOTIMPLEMENTED;
    Py_ssize_t n = PyList_GET_SIZE(lines);
    PyObject *out = PyList_New(0);
    PyObject *coords = PyByteArray_FromStringAndSize(NULL, n * 3 * sizeof(float));
    int started = 0, model = -1, model_serial = 0, model_open = 0, empty_model = 0;
    if (!out || !coords) goto error;
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject *line = PyList_GET_ITEM(lines, i);
        if (!PyUnicode_Check(line) || !PyUnicode_IS_ASCII(line)) goto fallback;
        const char *s = (const char *)PyUnicode_1BYTE_DATA(line);
        Py_ssize_t len = PyUnicode_GET_LENGTH(line);
        int hetero = len >= 6 && !memcmp(s, "HETATM", 6);
        if (!hetero && (len < 6 || memcmp(s, "ATOM  ", 6))) {
            if (len >= 6 && !memcmp(s, "MODEL ", 6)) {
                double number;
                if (empty_model || len < 14 || !decimal(s+10,4,&number,1)) goto fallback;
                model_serial = (int)number;
                ++model;
                model_open = empty_model = started = 1;
                continue;
            }
            if (len >= 6 && !memcmp(s, "ENDMDL", 6)) {
                if (empty_model) goto fallback;
                model_open = 0;
                continue;
            }
            if (!started) continue;
            if (len >= 6 && (!memcmp(s, "END   ", 6) || !memcmp(s, "CONECT", 6))) break;
            if ((len >= 6 && (!memcmp(s, "TER   ", 6) || !memcmp(s, "MASTER", 6)))
                    || (len == 4 && !memcmp(s, "END\n", 4))
                    || (len == 3 && !memcmp(s, "END", 3))) continue;
            if (strspn(s, " \t\r\n") == (size_t)len) continue;
            goto fallback;
        }
        started = 1;
        if (!model_open) { model_open = 1; model_serial = ++model; }
        empty_model = 0;
        if (len && s[len - 1] == '\n') --len;
        if (len < 66) goto fallback;
        for (int j = 0; j < (len < 78 ? len : 78); ++j)
            if ((unsigned char)s[j] < ' ' || s[j] == 127) goto fallback;

        double x, y, z, occ, temp, serial, resseq;
        if (!decimal(s+6,5,&serial,1) || !decimal(s+22,4,&resseq,1) ||
            !decimal(s+30,8,&x,0) || !decimal(s+38,8,&y,0) || !decimal(s+46,8,&z,0) ||
            !decimal(s+54,6,&occ,0) || occ < 0 || !decimal(s+60,6,&temp,0)) goto fallback;
        int begin = 12, stop = 16;
        while (begin < stop && s[begin] == ' ') ++begin;
        while (stop > begin && s[stop - 1] == ' ') --stop;
        if (begin == stop || memchr(s + begin, ' ', stop - begin)) { begin = 12; stop = 16; }
        PyObject *res = field(s + 17, 3);
        PyObject *elem = field(s + (len > 76 ? 76 : len), len > 78 ? 2 : len > 76 ? (int)(len - 76) : 0);
        if (!res || !elem) { Py_XDECREF(res); Py_XDECREF(elem); goto error; }
        const char *flag = " ";
        if (hetero) flag = (!PyUnicode_CompareWithASCIIString(res, "HOH") ||
                            !PyUnicode_CompareWithASCIIString(res, "WAT")) ? "W" : "H";
        int seglen = len < 72 ? 0 : len < 76 ? (int)(len - 72) : 4;
        PyObject *row = Py_BuildValue("(niis#s#s#Os#s#is#isddN)", i, model, model_serial, s+begin,
            (Py_ssize_t)(stop-begin), s+12, (Py_ssize_t)4, s+16, (Py_ssize_t)1,
            res, s+21, (Py_ssize_t)1, s+26, (Py_ssize_t)1, (int)resseq,
            s + (len < 72 ? len : 72), (Py_ssize_t)seglen, (int)serial, flag, occ, temp, elem);
        Py_DECREF(res);
        if (!row) goto error;
        float xyz[3] = {(float)x, (float)y, (float)z};
        memcpy(PyByteArray_AS_STRING(coords) + PyList_GET_SIZE(out) * sizeof(xyz), xyz, sizeof(xyz));
        int status = PyList_Append(out, row);
        Py_DECREF(row);
        if (status < 0) goto error;
    }
    if (!PyList_GET_SIZE(out) || empty_model) goto fallback;
    if (PyByteArray_Resize(coords, PyList_GET_SIZE(out) * 3 * sizeof(float)) < 0) goto error;
    return Py_BuildValue("(NN)", out, coords);
fallback:
    Py_DECREF(out);
    Py_DECREF(coords);
    Py_RETURN_NOTIMPLEMENTED;
error:
    Py_XDECREF(out);
    Py_XDECREF(coords);
    return NULL;
}
