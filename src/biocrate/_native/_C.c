#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <string.h>

/* Common UTF-8 records have short repeated keys and unescaped strings.
   Return NotImplemented for the full decoder on escapes, deep nesting,
   unusual numbers or syntax errors. Never swallow allocation failures. */
typedef struct {
    const char *p, *end;
    PyObject *keys[128];
} Reader;

static void skip_space(Reader *r) {
    while (r->p < r->end && (*r->p == ' ' || *r->p == '\n' || *r->p == '\r' || *r->p == '\t'))
        ++r->p;
}

static int take(Reader *r, char c) {
    if (r->p == r->end || *r->p != c) return 0;
    ++r->p;
    return 1;
}

static PyObject *read_string(Reader *r, int key) {
    if (!take(r, '"')) return NULL;
    const char *start = r->p;
    while (r->p < r->end && *r->p != '"') {
        if (*r->p == '\\' || (unsigned char)*r->p < 32) return NULL;
        ++r->p;
    }
    Py_ssize_t n = r->p - start;
    if (!take(r, '"')) return NULL;
    if (!key || n == 0 || n > 64)
        return PyUnicode_DecodeUTF8(start, n, NULL);

    unsigned slot = (n * 31 + start[0] * 7 + start[n - 1]) & 127;
    PyObject *cached = r->keys[slot];
    if (cached && PyUnicode_IS_ASCII(cached) && PyUnicode_GET_LENGTH(cached) == n &&
        memcmp(PyUnicode_1BYTE_DATA(cached), start, n) == 0)
        return Py_NewRef(cached);
    PyObject *value = PyUnicode_DecodeUTF8(start, n, NULL);
    if (value) Py_XSETREF(r->keys[slot], Py_NewRef(value));
    return value;
}

static int at_digit(Reader *r) {
    return r->p < r->end && *r->p >= '0' && *r->p <= '9';
}

static PyObject *read_number(Reader *r) {
    const char *start = r->p;
    int negative = take(r, '-');
    if (!at_digit(r)) return NULL;
    long long number = *r->p++ - '0';
    if (number) {
        while (at_digit(r)) {
            if (r->p - start >= 18) return NULL;
            number = number * 10 + (*r->p++ - '0');
        }
    }
    if (r->p == r->end || (*r->p != '.' && *r->p != 'e' && *r->p != 'E'))
        return PyLong_FromLongLong(negative ? -number : number);
    if (take(r, '.')) {
        if (!at_digit(r)) return NULL;
        while (at_digit(r)) ++r->p;
    }
    if (take(r, 'e') || take(r, 'E')) {
        if (!take(r, '+')) take(r, '-');
        if (!at_digit(r)) return NULL;
        while (at_digit(r)) ++r->p;
    }
    /* PyBytes guarantees a trailing NUL. Check the exact token boundary. */
    char *end;
    double value = PyOS_string_to_double(start, &end, NULL);
    if (PyErr_Occurred() || end != r->p || !Py_IS_FINITE(value)) return NULL;
    return PyFloat_FromDouble(value);
}

static PyObject *read_value(Reader *r, unsigned depth) {
    skip_space(r);
    if (r->p == r->end || depth > 64) return NULL;
    char c = *r->p;
    if (c == '"') return read_string(r, 0);
    if (c == '-' || at_digit(r)) return read_number(r);
    if (c == 't' || c == 'f' || c == 'n') {
        const char *word = c == 't' ? "true" : c == 'f' ? "false" : "null";
        Py_ssize_t n = c == 'f' ? 5 : 4;
        if (r->end - r->p < n || memcmp(r->p, word, n)) return NULL;
        r->p += n;
        return Py_NewRef(c == 't' ? Py_True : c == 'f' ? Py_False : Py_None);
    }
    if (c != '[' && c != '{') return NULL;
    ++r->p;
    int object = c == '{';
    char close = object ? '}' : ']';
    PyObject *result = object ? PyDict_New() : PyList_New(0);
    if (!result) return NULL;
    skip_space(r);
    if (take(r, close)) return result;
    do {
        PyObject *key = NULL;
        if (object) {
            skip_space(r);
            key = read_string(r, 1);
            if (!key) break;
            skip_space(r);
            if (!take(r, ':')) {
                Py_DECREF(key);
                break;
            }
        }
        PyObject *value = read_value(r, depth + 1);
        int status = -1;
        if (value) {
            status = object ? PyDict_SetItem(result, key, value) : PyList_Append(result, value);
            Py_DECREF(value);
        }
        Py_XDECREF(key);
        if (status < 0) break;
        skip_space(r);
        if (take(r, close)) return result;
    } while (take(r, ','));
    Py_DECREF(result);
    return NULL;
}

static PyObject *json_loads(PyObject *self, PyObject *data) {
    char *s;
    Py_ssize_t size;
    if (PyBytes_AsStringAndSize(data, &s, &size) < 0) return NULL;
    Reader r = {s, s + size, {NULL}};
    PyObject *value = read_value(&r, 0);
    for (int i = 0; i < 128; ++i) Py_XDECREF(r.keys[i]);
    if (PyErr_Occurred()) return NULL;
    skip_space(&r);
    if (value && r.p == r.end) return value;
    Py_XDECREF(value);
    Py_RETURN_NOTIMPLEMENTED;
}

/* Two bits per base, with a bounded table for short DNA k-mers. */
static PyObject *count_kmers(PyObject *self, PyObject *args) {
    const char *seq;
    Py_ssize_t length;
    int k, canonical;
    if (!PyArg_ParseTuple(args, "s#ip", &seq, &length, &k, &canonical)) return NULL;
    if (k < 1 || k > 10) {
        PyErr_SetString(PyExc_ValueError, "native k must be between 1 and 10");
        return NULL;
    }
    unsigned size = 1u << (2 * k);
    Py_ssize_t *counts = PyMem_Calloc(size, sizeof(*counts));
    if (!counts) return PyErr_NoMemory();
    unsigned forward = 0, reverse = 0;
    Py_ssize_t valid = 0;
    for (Py_ssize_t i = 0; i < length; ++i) {
        unsigned base;
        switch (seq[i]) {
            case 'A': base = 0; break;
            case 'C': base = 1; break;
            case 'G': base = 2; break;
            case 'T': base = 3; break;
            default: valid = 0; forward = reverse = 0; continue;
        }
        forward = ((forward << 2) | base) & (size - 1);
        reverse = (reverse >> 2) | ((3u - base) << (2 * (k - 1)));
        if (++valid >= k) ++counts[canonical && reverse < forward ? reverse : forward];
    }
    PyObject *result = PyDict_New();
    for (unsigned i = 0; result && i < size; ++i) {
        if (!counts[i]) continue;
        char word[11];
        word[k] = '\0';
        for (int j = 0; j < k; ++j)
            word[k - 1 - j] = "ACGT"[(i >> (2 * j)) & 3];
        PyObject *count = PyLong_FromSsize_t(counts[i]);
        if (!count || PyDict_SetItemString(result, word, count) < 0) Py_CLEAR(result);
        Py_XDECREF(count);
    }
    PyMem_Free(counts);
    return result;
}

/* Fast path for stripped ASCII SMILES. Python owns validation messages. */
static PyObject *split_reaction(PyObject *self, PyObject *text) {
    if (!PyUnicode_CheckExact(text) || !PyUnicode_IS_ASCII(text))
        Py_RETURN_NOTIMPLEMENTED;
    Py_ssize_t n = PyUnicode_GET_LENGTH(text);
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(text);
    PyObject *parts = PyTuple_New(3);
    if (!parts) return NULL;
    for (int j = 0; j < 3; ++j) {
        PyObject *side = PyList_New(0);
        if (!side) {
            Py_DECREF(parts);
            return NULL;
        }
        PyTuple_SET_ITEM(parts, j, side);
    }
    int group = 0;
    Py_ssize_t start = 0;
    for (Py_ssize_t i = 0; i <= n; ++i) {
        int c = i == n ? 0 : s[i];
        if (i != n && c <= 32) goto fallback;
        if (i != n && c != '.' && c != '>') continue;
        if (i == start) {
            if (group != 1 || c != '>' || s[i - 1] != '>') goto fallback;
        } else {
            PyObject *token = PyUnicode_Substring(text, start, i);
            if (!token || PyList_Append(PyTuple_GET_ITEM(parts, group), token) < 0) {
                Py_XDECREF(token);
                Py_DECREF(parts);
                return NULL;
            }
            Py_DECREF(token);
        }
        if (c == '>' && ++group > 2) goto fallback;
        start = i + 1;
    }
    if (group == 2) return parts;
fallback:
    Py_DECREF(parts);
    Py_RETURN_NOTIMPLEMENTED;
}

PyObject *normalize_sequence(PyObject *, PyObject *);
PyObject *phred_totals(PyObject *, PyObject *);
PyObject *parse_rhea_equation(PyObject *, PyObject *);
PyObject *parse_rhea_xref(PyObject *, PyObject *);

PyObject *cif_columns(PyObject *, PyObject *);
PyObject *cif_tokens(PyObject *, PyObject *);
PyObject *pdb_atoms(PyObject *, PyObject *);
PyObject *min_distances(PyObject *, PyObject *);

PyObject *ascii_counts(PyObject *, PyObject *);
PyObject *fasta_records(PyObject *, PyObject *);
PyObject *tsv_row(PyObject *, PyObject *);

PyObject *fasta_header_offsets(PyObject *, PyObject *);
PyObject *clean_sequence_offsets(PyObject *, PyObject *);
PyObject *fastq_records(PyObject *, PyObject *);

PyObject *component_labels(PyObject *, PyObject *);

static PyMethodDef methods[] = {
    {"component_labels", component_labels, METH_O, "Label pair components by their first row."},
    {"fasta_header_offsets", fasta_header_offsets, METH_VARARGS, "Index an ASCII FASTA block."},
    {"clean_sequence_offsets", clean_sequence_offsets, METH_VARARGS, "Clean ASCII sequences with source offsets."},
    {"fastq_records", fastq_records, METH_VARARGS, "Parse consecutive ordinary four-line FASTQ records."},
    {"ascii_counts", ascii_counts, METH_O, "Count symbols in a normalized ASCII sequence."},
    {"fasta_records", fasta_records, METH_VARARGS, "Parse a block of complete FASTA records."},
    {"tsv_row", tsv_row, METH_VARARGS, "Parse a plain fixed-width TSV row."},
    {"cif_columns", cif_columns, METH_VARARGS, "Decode selected mmCIF columns."},
    {"cif_tokens", cif_tokens, METH_O, "Tokenize common mmCIF text."},
    {"pdb_atoms", pdb_atoms, METH_O, "Decode common fixed-width PDB atom records."},
    {"min_distances", min_distances, METH_VARARGS, "Batch closest-point distances."},
    {"normalize_sequence", normalize_sequence, METH_VARARGS, "Clean and check an ASCII sequence."},
    {"phred_totals", phred_totals, METH_O, "Sum Phred scores and count Q20/Q30 bases."},
    {"parse_rhea_equation", parse_rhea_equation, METH_O, "Parse common ChEBI equations."},
    {"parse_rhea_xref", parse_rhea_xref, METH_O, "Parse a four-column Rhea cross-reference."},
    {"split_reaction", split_reaction, METH_O, "Split common reaction SMILES."},
    {"json_loads", json_loads, METH_O, "Decode common JSON bytes or return NotImplemented."},
    {"count_kmers", count_kmers, METH_VARARGS, "Count short k-mers in normalized DNA."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {PyModuleDef_HEAD_INIT, "_C", NULL, -1, methods};

PyMODINIT_FUNC PyInit__C(void) {
    return PyModule_Create(&module);
}
