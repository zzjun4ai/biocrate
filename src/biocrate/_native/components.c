#define PY_SSIZE_T_CLEAN
#include <Python.h>

static Py_ssize_t representative(Py_ssize_t *parent, Py_ssize_t i) {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

PyObject *component_labels(PyObject *self, PyObject *pairs) {
    PyObject *iterator = PyObject_GetIter(pairs);
    if (!iterator) return NULL;
    PyObject *enzymes = PyDict_New(), *reactions = PyDict_New(), *labels = NULL;
    Py_ssize_t *parent = NULL, count = 0, capacity = 0;
    if (!enzymes || !reactions) goto done;
    PyObject *pair;
    while ((pair = PyIter_Next(iterator))) {
        if (!PyTuple_Check(pair) || PyTuple_GET_SIZE(pair) != 2) {
            Py_DECREF(pair);
            PyErr_SetString(PyExc_ValueError, "Expected a two-item pair");
            goto done;
        }
        if (count == capacity) {
            if (capacity > PY_SSIZE_T_MAX / (2 * sizeof(*parent))) {
                Py_DECREF(pair);
                PyErr_NoMemory();
                goto done;
            }
            capacity = capacity ? capacity * 2 : 1024;
            Py_ssize_t *expanded = PyMem_Realloc(parent, capacity * sizeof(*parent));
            if (!expanded) { Py_DECREF(pair); PyErr_NoMemory(); goto done; }
            parent = expanded;
        }
        PyObject *index = PyLong_FromSsize_t(count);
        if (!index) { Py_DECREF(pair); goto done; }
        PyObject *enzyme_index = PyDict_SetDefault(enzymes, PyTuple_GET_ITEM(pair, 0), index);
        PyObject *reaction_index = enzyme_index
            ? PyDict_SetDefault(reactions, PyTuple_GET_ITEM(pair, 1), index) : NULL;
        Py_DECREF(index);
        Py_DECREF(pair);
        if (!reaction_index) goto done;
        parent[count] = count;
        Py_ssize_t a = representative(parent, PyLong_AsSsize_t(enzyme_index));
        Py_ssize_t b = representative(parent, PyLong_AsSsize_t(reaction_index));
        parent[count] = a < b ? a : b;
        parent[a > b ? a : b] = parent[count];
        ++count;
    }
    if (PyErr_Occurred()) goto done;
    labels = PyList_New(count);
    if (!labels) goto done;
    for (Py_ssize_t i = 0; i < count; ++i) {
        PyObject *label = PyLong_FromSsize_t(representative(parent, i));
        if (!label) { Py_CLEAR(labels); goto done; }
        PyList_SET_ITEM(labels, i, label);
    }
done:
    PyMem_Free(parent);
    Py_XDECREF(enzymes);
    Py_XDECREF(reactions);
    Py_DECREF(iterator);
    return labels;
}
