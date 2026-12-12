#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>
#include <string.h>

PyObject *ascii_counts(PyObject *self, PyObject *seq) {
    if (!PyUnicode_Check(seq) || !PyUnicode_IS_ASCII(seq)) Py_RETURN_NOTIMPLEMENTED;
    Py_ssize_t n = PyUnicode_GET_LENGTH(seq), hist[128] = {0}, k = 0;
    const Py_UCS1 *p = PyUnicode_1BYTE_DATA(seq);
    unsigned char order[128];
    for (Py_ssize_t i = 0; i < n; ++i)
        if (!hist[p[i]]++) order[k++] = p[i];
    PyObject *out = PyDict_New();
    if (!out) return NULL;
    for (Py_ssize_t i = 0; i < k; ++i) {
        PyObject *key = PyUnicode_FromOrdinal(order[i]);
        PyObject *count = PyLong_FromSsize_t(hist[order[i]]);
        int rc = key && count ? PyDict_SetItem(out, key, count) : -1;
        Py_XDECREF(key);
        Py_XDECREF(count);
        if (rc < 0) { Py_DECREF(out); return NULL; }
    }
    return out;
}

static int whitespace(unsigned char c) {
    return (c >= 9 && c <= 13) || (c >= 28 && c <= 32);
}

/* Most sequence lines contain printable ASCII without spaces. Check eight bytes at a time. */
static int unbroken_ascii(const char *s, const char *end) {
    while (end - s >= 8) {
        uint64_t word;
        memcpy(&word, s, sizeof(word));
        if ((word | (word - UINT64_C(0x2121212121212121))) & UINT64_C(0x8080808080808080)) return 0;
        s += 8;
    }
    while (s < end) {
        unsigned char c = (unsigned char)*s++;
        if (c <= 32 || c >= 128) return 0;
    }
    return 1;
}

static int fasta_append(PyObject *out, const char *head, Py_ssize_t h, const char *seq, Py_ssize_t n) {
    PyObject *row = Py_BuildValue("(s#s#)", head, h, seq, n);
    if (!row) return -1;
    int rc = PyList_Append(out, row);
    Py_DECREF(row);
    return rc;
}

/* Blocks begin and end at record boundaries. Recover errors with the line parser. */
PyObject *fasta_records(PyObject *self, PyObject *args) {
    PyObject *text;
    int full;
    if (!PyArg_ParseTuple(args, "O!p", &PyBytes_Type, &text, &full)) return NULL;
    const char *s = PyBytes_AS_STRING(text);
    const char *end = s + PyBytes_GET_SIZE(text), *head = NULL;
    Py_ssize_t h = 0, n = 0;
    char *seq = PyMem_Malloc((end - s) + 1);
    if (!seq) return PyErr_NoMemory();
    PyObject *out = PyList_New(0);
    if (!out) goto error;
    while (s < end) {
        const char *nl = memchr(s, '\n', end - s);
        if (!nl) nl = end;
        const char *stop = nl;
        if (stop > s && stop[-1] == '\r') --stop;
        while (s < stop && whitespace(*s) && *s != '\r') ++s;
        while (s < stop && whitespace(stop[-1]) && stop[-1] != '\r') --stop;
        if (s < stop) {
            if (*s == '>') {
                if (head && fasta_append(out, head, h, seq, n) < 0) goto error;
                while (++s < stop && whitespace(*s) && *s != '\r') {}
                if (s == stop) goto fallback;
                for (const char *p = s; p < stop; ++p)
                    if ((unsigned char)*p > 127 || *p == '\r') goto fallback;
                head = s;
                if (!full) while (s < stop && !whitespace(*s)) ++s;
                h = (full ? stop : s) - head;
                n = 0;
            } else {
                if (!head) goto fallback;
                if (unbroken_ascii(s, stop)) {
                    memcpy(seq + n, s, stop - s);
                    n += stop - s;
                } else {
                    for (; s < stop; ++s) {
                        if ((unsigned char)*s > 127 || *s == '\r') goto fallback;
                        if (!whitespace(*s)) seq[n++] = *s;
                    }
                }
            }
        }
        s = nl < end ? nl + 1 : end;
    }
    if (head && fasta_append(out, head, h, seq, n) < 0) goto error;
    PyMem_Free(seq);
    return out;
fallback:
    PyMem_Free(seq);
    Py_DECREF(out);
    Py_RETURN_NOTIMPLEMENTED;
error:
    PyMem_Free(seq);
    Py_XDECREF(out);
    return NULL;
}

/* Quote handling, limits and malformed rows belong to csv.reader. */
PyObject *tsv_row(PyObject *self, PyObject *args) {
    PyObject *keys, *line;
    Py_ssize_t limit;
    if (!PyArg_ParseTuple(args, "O!Un", &PyTuple_Type, &keys, &line, &limit)) return NULL;
    if (!PyUnicode_IS_ASCII(line)) Py_RETURN_NOTIMPLEMENTED;
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(line);
    Py_ssize_t n = PyUnicode_GET_LENGTH(line), start = 0, j = 0;
    if (n && s[n-1] == '\n') --n;
    if (n && s[n-1] == '\r') --n;
    if (!n) Py_RETURN_NOTIMPLEMENTED;
    PyObject *out = PyDict_New();
    if (!out) return NULL;
    for (Py_ssize_t i = 0; i <= n; ++i) {
        if (i < n && (s[i] == '"' || s[i] == '\r' || s[i] == '\n')) goto fallback;
        if (i < n && s[i] != '\t') continue;
        if (j >= PyTuple_GET_SIZE(keys) || i - start > limit) goto fallback;
        PyObject *v = PyUnicode_Substring(line, start, i);
        int rc = v ? PyDict_SetItem(out, PyTuple_GET_ITEM(keys, j), v) : -1;
        Py_XDECREF(v);
        if (rc < 0) { Py_DECREF(out); return NULL; }
        start = i + 1;
        ++j;
    }
    if (j == PyTuple_GET_SIZE(keys)) return out;
fallback:
    Py_DECREF(out);
    Py_RETURN_NOTIMPLEMENTED;
}


static int ascii_bytes(const char *start, const char *end) {
    while (end - start >= 8) {
        uint64_t word;
        memcpy(&word, start, sizeof(word));
        if (word & UINT64_C(0x8080808080808080)) return 0;
        start += 8;
    }
    while (start < end) {
        if ((unsigned char)*start++ > 127) return 0;
    }
    return 1;
}

PyObject *fasta_header_offsets(PyObject *self, PyObject *args) {
    PyObject *block;
    int seen_header;
    if (!PyArg_ParseTuple(args, "O!p", &PyBytes_Type, &block, &seen_header)) return NULL;
    const char *base = PyBytes_AS_STRING(block), *end = base + PyBytes_GET_SIZE(block);
    if (!ascii_bytes(base, end)) Py_RETURN_NOTIMPLEMENTED;
    PyObject *rows = PyList_New(0);
    if (!rows) return NULL;
    for (const char *line = base; line < end;) {
        const char *stop = line;
        while (stop < end && *stop != '\r' && *stop != '\n') ++stop;
        const char *p = line;
        while (p < stop && whitespace(*p)) ++p;
        if (p < stop) {
            if (*p == '>') {
                do { ++p; } while (p < stop && whitespace(*p));
                if (p == stop) goto fallback;
                const char *first = p;
                while (p < stop && !whitespace(*p)) ++p;
                PyObject *row = Py_BuildValue("(s#n)", first, (Py_ssize_t)(p - first), (Py_ssize_t)(line - base));
                if (!row) goto error;
                int status = PyList_Append(rows, row);
                Py_DECREF(row);
                if (status < 0) goto error;
                seen_header = 1;
            } else if (!seen_header) goto fallback;
        }
        line = stop < end ? stop + 1 : end;
        if (line < end && *stop == '\r' && *line == '\n') ++line;
    }
    return rows;
fallback:
    Py_DECREF(rows);
    Py_RETURN_NOTIMPLEMENTED;
error:
    Py_DECREF(rows);
    return NULL;
}

PyObject *clean_sequence_offsets(PyObject *self, PyObject *args) {
    PyObject *text;
    const char *alphabet;
    int remove_gaps, remove_stop;
    if (!PyArg_ParseTuple(args, "Uspp", &text, &alphabet, &remove_gaps, &remove_stop)) return NULL;
    if (!PyUnicode_IS_ASCII(text)) Py_RETURN_NOTIMPLEMENTED;
    int allowed[128] = {0};
    for (const unsigned char *p = (const unsigned char *)alphabet; *p; ++p) {
        if (*p > 127) Py_RETURN_NOTIMPLEMENTED;
        allowed[*p] = 1;
    }
    Py_ssize_t n = PyUnicode_GET_LENGTH(text), count = 0;
    const Py_UCS1 *input = PyUnicode_1BYTE_DATA(text);
    if (remove_stop) {
        Py_ssize_t end = n;
        while (end && (whitespace(input[end - 1]) ||
                       (remove_gaps && (input[end - 1] == '-' || input[end - 1] == '.')))) --end;
        if (end && input[end - 1] == '*') n = end - 1;
    }
    for (Py_ssize_t i = 0; i < n; ++i) {
        unsigned char c = input[i];
        if (whitespace(c) || (remove_gaps && (c == '-' || c == '.'))) continue;
        if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
        if (!allowed[c]) Py_RETURN_NOTIMPLEMENTED;
        ++count;
    }
    PyObject *positions = PyTuple_New(count);
    if (!positions) return NULL;
    PyObject *sequence = PyUnicode_New(count, 127);
    if (!sequence) { Py_DECREF(positions); return NULL; }
    Py_UCS1 *output = PyUnicode_1BYTE_DATA(sequence);
    for (Py_ssize_t i = 0, j = 0; i < n; ++i) {
        unsigned char c = input[i];
        if (whitespace(c) || (remove_gaps && (c == '-' || c == '.'))) continue;
        PyObject *index = PyLong_FromSsize_t(i);
        if (!index) { Py_DECREF(sequence); Py_DECREF(positions); return NULL; }
        output[j] = (c >= 'a' && c <= 'z') ? c - 'a' + 'A' : c;
        PyTuple_SET_ITEM(positions, j++, index);
    }
    return Py_BuildValue("(NN)", sequence, positions);
}

static int fastq_line(const char **cursor, const char *end, const char **line, Py_ssize_t *size, int eof) {
    const char *start = *cursor;
    if (start == end) return 0;
    const char *nl = memchr(start, '\n', end - start);
    if (!nl && !eof) return 0;
    const char *stop = nl ? nl : end;
    if (stop > start && stop[-1] == '\r') --stop;
    *line = start;
    *size = stop - start;
    *cursor = nl ? nl + 1 : end;
    return 1;
}

PyObject *fastq_records(PyObject *self, PyObject *args) {
    PyObject *block;
    int full, eof, supported = 1;
    if (!PyArg_ParseTuple(args, "O!pp", &PyBytes_Type, &block, &full, &eof)) return NULL;
    const char *base = PyBytes_AS_STRING(block), *end = base + PyBytes_GET_SIZE(block), *p = base;
    const char *record = p;
    PyObject *rows = PyList_New(0);
    if (!rows) return NULL;
    while (p < end) {
        record = p;
        const char *title, *seq, *plus, *quality;
        Py_ssize_t h, n, skip, q;
        if (!fastq_line(&p, end, &title, &h, eof) || !fastq_line(&p, end, &seq, &n, eof) ||
            !fastq_line(&p, end, &plus, &skip, eof) || !fastq_line(&p, end, &quality, &q, eof)) {
            supported = !eof;
            break;
        }
        if (p == end && !eof) break;  /* Match the parser's lookahead before yielding. */
        if ((p < end && *p != '@') || h < 2 || title[0] != '@'  || skip != 1 || plus[0] != '+' ||
            n == 0 || n != q || !unbroken_ascii(seq, seq + n) || !unbroken_ascii(quality, quality + q) || memchr(quality, 127, q)) {
            supported = 0;
            break;
        }
        ++title;
        --h;
        while (h && whitespace((unsigned char)title[h - 1])) --h;
        if (!h || whitespace((unsigned char)title[0])) { supported = 0; break; }
        Py_ssize_t name = h;
        for (Py_ssize_t i = 0; i < h; ++i) {
            unsigned char c = (unsigned char)title[i];
            if (c > 126 || (c < 32 && c != '\t')) { supported = 0; break; }
            if (!full && name == h && whitespace(c)) name = i;
        }
        if (!supported) break;
        PyObject *row = Py_BuildValue("(s#s#s#)", title, name, seq, n, quality, q);
        if (!row) { Py_DECREF(rows); return NULL; }
        int status = PyList_Append(rows, row);
        Py_DECREF(row);
        if (status < 0) { Py_DECREF(rows); return NULL; }
        record = p;
    }
    return Py_BuildValue("(Nni)", rows, (Py_ssize_t)(record - base), supported);
}
