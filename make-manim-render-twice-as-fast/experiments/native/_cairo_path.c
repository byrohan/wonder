/* Send a contiguous run of cubic curves to Pycairo without allocating
 * Python float objects for each handle. No ownership of the buffer or
 * cairo_t escapes the call. Uses only public Pycairo and CPython APIs. */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <py3cairo.h>
#include <stdint.h>
#include <string.h>

static PyObject *
append_cubics(PyObject *self, PyObject *args)
{
    PyObject *context, *array;
    Py_buffer view;
    if (!PyArg_ParseTuple(args, "O!O:append_cubics", &PycairoContext_Type,
                          &context, &array))
        return NULL;
    if (PyObject_GetBuffer(array, &view, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT) < 0)
        return NULL;
    if (view.ndim != 2 || view.shape[1] != 3 || view.shape[0] % 4 != 0 ||
        view.itemsize != sizeof(double) || strcmp(view.format, "d") != 0 ||
        (uintptr_t)view.buf % _Alignof(double) != 0) {
        PyBuffer_Release(&view);
        PyErr_SetString(PyExc_ValueError, "expected aligned native doubles of shape (4*n, 3)");
        return NULL;
    }
    cairo_t *ctx = PycairoContext_GET(context);
    const double *p = view.buf;
    const Py_ssize_t n = view.shape[0];
    if (n) {
        cairo_new_sub_path(ctx);
        cairo_move_to(ctx, p[0], p[1]);
        for (Py_ssize_t i = 0; i < n; i += 4, p += 12)
            cairo_curve_to(ctx, p[3], p[4], p[6], p[7], p[9], p[10]);
    }
    PyBuffer_Release(&view);
    if (Pycairo_Check_Status(cairo_status(ctx)))
        return NULL;
    Py_RETURN_NONE;
}

static PyMethodDef methods[] = {
    {"append_cubics", append_cubics, METH_VARARGS,
     "Append one subpath of (4*n, 3) doubles to a Cairo context."},
    {NULL, NULL, 0, NULL}
};
static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_cairo_path", NULL, -1, methods
};

PyMODINIT_FUNC PyInit__cairo_path(void)
{
    if (import_cairo() < 0)
        return NULL;
    return PyModule_Create(&module);
}
