#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <string.h>

/* Restrict fast paths to common ASCII forms. Python handles Unicode, uncommon
   records and validation messages. Allocation errors must always propagate. */
PyObject *normalize_sequence(PyObject *self, PyObject *args) {
    PyObject *text;
    const char *alphabet;
    if (!PyArg_ParseTuple(args, "Os", &text, &alphabet)) return NULL;
    if (!PyUnicode_CheckExact(text) || !PyUnicode_IS_ASCII(text))
        Py_RETURN_NOTIMPLEMENTED;
    unsigned char allowed[256] = {0};
    for (; *alphabet; ++alphabet) allowed[(unsigned char)*alphabet] = 1;
    Py_ssize_t n = PyUnicode_GET_LENGTH(text);
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(text);
    PyObject *out = PyUnicode_New(n, 127);
    if (!out) return NULL;
    Py_UCS1 *dest = PyUnicode_1BYTE_DATA(out);
    Py_ssize_t used = 0;
    for (Py_ssize_t i = 0; i < n; ++i) {
        unsigned char c = s[i];
        if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
        if (allowed[c]) dest[used++] = c;
        else if (!Py_UNICODE_ISSPACE(c)) {
            Py_DECREF(out);
            Py_RETURN_NOTIMPLEMENTED;
        }
    }
    if (!used) {
        Py_DECREF(out);
        Py_RETURN_NOTIMPLEMENTED;
    }
    if (used < n && PyUnicode_Resize(&out, used) < 0) {
        Py_XDECREF(out);
        return NULL;
    }
    return out;
}

/* Called on a validated Phred+33 string. */
PyObject *phred_totals(PyObject *self, PyObject *quality) {
    if (!PyUnicode_Check(quality) || !PyUnicode_IS_ASCII(quality))
        Py_RETURN_NOTIMPLEMENTED;
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(quality);
    Py_ssize_t n = PyUnicode_GET_LENGTH(quality);
    Py_ssize_t q20 = 0, q30 = 0;
    unsigned long long total = 0;
    for (Py_ssize_t i = 0; i < n; ++i) {
        if (s[i] < 33 || s[i] > 126) Py_RETURN_NOTIMPLEMENTED;
        total += s[i] - 33;
        q20 += s[i] >= 53;
        q30 += s[i] >= 63;
    }
    return Py_BuildValue("(Knn)", total, q20, q30);
}

static int ascii_digit(unsigned char c) {
    return c >= '0' && c <= '9';
}

/* The common case is one ChEBI ID per participant and a small positive integer
   coefficient. Compound groups and symbolic coefficients use the general parser. */
PyObject *parse_rhea_equation(PyObject *self, PyObject *text) {
    if (!PyUnicode_CheckExact(text) || !PyUnicode_IS_ASCII(text))
        Py_RETURN_NOTIMPLEMENTED;
    const Py_UCS1 *s = PyUnicode_1BYTE_DATA(text);
    Py_ssize_t n = PyUnicode_GET_LENGTH(text), i = 0;
    const char *arrow = NULL;
    PyObject *result = NULL, *left = PyList_New(0), *right = PyList_New(0);
    if (!left || !right) goto done;
    for (;;) {
        int count = 1;
        if (i < n && ascii_digit(s[i])) {
            if (s[i] == '0') goto done;
            count = 0;
            while (i < n && ascii_digit(s[i])) {
                if (count >= 10000000) goto done;
                count = count * 10 + s[i++] - '0';
            }
            if (i == n || s[i++] != ' ') goto done;
        }
        if (n - i < 7 || memcmp(s + i, "CHEBI:", 6) || !ascii_digit(s[i + 6])) goto done;
        Py_ssize_t start = i;
        i += 7;
        while (i < n && ascii_digit(s[i])) ++i;
        PyObject *item = Py_BuildValue("{s:i,s:[s#]}", "coefficient", count,
                                       "chebi_ids", (const char *)s + start, i - start);
        if (!item) goto done;
        int rc = PyList_Append(arrow ? right : left, item);
        Py_DECREF(item);
        if (rc < 0) goto done;
        if (i == n) {
            if (arrow) result = Py_BuildValue("{s:O,s:s,s:O}", "left", left,
                                              "arrow", arrow, "right", right);
            break;
        }
        if (n - i < 3 || s[i++] != ' ') goto done;
        if (s[i] == '+') ++i;
        else if (arrow) goto done;
        else if (s[i] == '=') {
            ++i;
            if (s[i] == '>') { arrow = "=>"; ++i; }
            else arrow = "=";
        } else if (n - i >= 3 && !memcmp(s + i, "<=>", 3)) {
            arrow = "<=>";
            i += 3;
        } else goto done;
        if (i == n || s[i++] != ' ') goto done;
    }
done:
    Py_XDECREF(left);
    Py_XDECREF(right);
    if (!result && !PyErr_Occurred()) Py_RETURN_NOTIMPLEMENTED;
    return result;
}

PyObject *parse_rhea_xref(PyObject *self, PyObject *text) {
    if (!PyUnicode_CheckExact(text) || !PyUnicode_IS_ASCII(text))
        Py_RETURN_NOTIMPLEMENTED;
    const char *s = (const char *)PyUnicode_1BYTE_DATA(text);
    Py_ssize_t n = PyUnicode_GET_LENGTH(text), i = 0;
    while (n > 0 && (s[n-1] == '\r' || s[n-1] == '\n')) --n;
    char ids[2][32] = {"RHEA:", "RHEA:"}, code[3] = {0};
    for (int j = 0; j < 2; ++j) {
        Py_ssize_t start = i;
        while (i < n && ascii_digit(s[i])) ++i;
        if (i == start || i - start > 26 || s[start] == '0' || i == n || s[i] != '\t')
            Py_RETURN_NOTIMPLEMENTED;
        memcpy(ids[j] + 5, s + start, i - start);
        ++i;
        if (j == 0) {
            if (n - i < 3 || s[i + 2] != '\t') Py_RETURN_NOTIMPLEMENTED;
            memcpy(code, s + i, 2);
            i += 3;
        }
    }
    if (i == n || (strcmp(code, "UN") && strcmp(code, "LR") && strcmp(code, "RL") && strcmp(code, "BI")))
        Py_RETURN_NOTIMPLEMENTED;
    if ((!strcmp(code, "UN")) != (!strcmp(ids[0], ids[1]))) Py_RETURN_NOTIMPLEMENTED;
    for (Py_ssize_t k = i; k < n; ++k)
        if ((unsigned char)s[k] <= 32) Py_RETURN_NOTIMPLEMENTED;
    return Py_BuildValue("{s:s,s:s,s:s,s:s#}", "rhea_id", ids[0], "direction", code,
                         "master_id", ids[1], "external_id", s+i, n-i);
}
