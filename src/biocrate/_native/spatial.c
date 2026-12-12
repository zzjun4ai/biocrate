#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <string.h>

static int coordinates(PyObject *object, Py_buffer *view) {
    if (PyObject_GetBuffer(object, view, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT) < 0) return 0;
    if (view->ndim != 2 || view->shape[1] != 3 || strcmp(view->format, "d") ||
        view->itemsize != sizeof(double)) {
        PyBuffer_Release(view);
        PyErr_SetString(PyExc_ValueError, "Expected contiguous float64 coordinates of shape (N, 3)");
        return 0;
    }
    return 1;
}

PyObject *min_distances(PyObject *self, PyObject *args) {
    PyObject *a, *b;
    Py_buffer coords, queries;
    if (!PyArg_ParseTuple(args, "OO", &a, &b) || !coordinates(a, &coords)) return NULL;
    if (!coordinates(b, &queries)) { PyBuffer_Release(&coords); return NULL; }
    Py_ssize_t n = coords.shape[0], m = queries.shape[0];
    PyObject *out = PyBytes_FromStringAndSize(NULL, n * sizeof(double));
    if (out) {
        char *result = PyBytes_AS_STRING(out);
        const char *c = coords.buf, *q = queries.buf;
        Py_BEGIN_ALLOW_THREADS
        for (Py_ssize_t i = 0; i < n; ++i) {
            double p[3], best = HUGE_VAL;
            memcpy(p, c + (3 * i) * sizeof(double), sizeof(p));
            for (Py_ssize_t j = 0; j < m; ++j) {
                double xyz[3];
                memcpy(xyz, q + (3 * j) * sizeof(double), sizeof(xyz));
                double x = p[0]-xyz[0], y = p[1]-xyz[1], z = p[2]-xyz[2];
                double sq = x*x + y*y + z*z;
                if (sq < best) best = sq;
            }
            best = sqrt(best);
            memcpy(result + i*sizeof(double), &best, sizeof(best));
        }
        Py_END_ALLOW_THREADS
    }
    PyBuffer_Release(&coords);
    PyBuffer_Release(&queries);
    return out;
}
