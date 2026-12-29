#ifndef PY_ARRAYS_H
#define PY_ARRAYS_H

#include <nanobind/nanobind.h>

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * Arrays of numbers between Python and the C++ interface of Mutation++.
 *
 * An argument is a list, a tuple, a numpy array or another sequence of
 * numbers.  It is refused when it holds fewer numbers than the function reads.
 * A result is a new one-dimensional numpy array of doubles that the C++
 * function fills in place.
 */
namespace pyarrays {

namespace py = nanobind;

inline bool isNumberSequence(PyObject* p_object)
{
    return PySequence_Check(p_object) && !PyUnicode_Check(p_object) &&
        !PyBytes_Check(p_object) && !PyByteArray_Check(p_object);
}

inline bool isAnything(PyObject*) { return true; }

/// Type of an array argument, with the name shown in the signatures.
class NumberSequence : public py::object
{
    NB_OBJECT_DEFAULT(NumberSequence, object,
        "collections.abc.Sequence[float]", isNumberSequence)
};

/// Type of an array result, with the name shown in the signatures.
class NumberArray : public py::object
{
    NB_OBJECT_DEFAULT(NumberArray, object,
        "numpy.ndarray[dtype=float64, shape=(*), order='C']", isAnything)
};

/**
 * An attribute of the numpy module, looked up at the first use.  The
 * reference is kept for as long as the process lives: giving it back after
 * the interpreter has gone would be an error.
 */
inline PyObject* numpyAttribute(const char* name)
{
    py::object attribute = py::module_::import_("numpy").attr(name);
    return attribute.release().ptr();
}

/// The function numpy.zeros.
inline PyObject* numpyZeros()
{
    static PyObject* const p_zeros = numpyAttribute("zeros");
    return p_zeros;
}

/// The type numpy.ndarray.
inline PyTypeObject* numpyArrayType()
{
    static PyObject* const p_type = numpyAttribute("ndarray");
    return reinterpret_cast<PyTypeObject*>(p_type);
}

/**
 * The memory of a Python object that lends it (a numpy array), given back
 * when this object goes away.
 */
class LentMemory
{
public:
    LentMemory() : m_held(false) { }
    ~LentMemory() { giveBack(); }

    /**
     * Asks the object for its memory with its shape, steps and item type.
     * Returns false, with no Python error left behind, if it lends none.
     */
    bool borrow(PyObject* p_object, bool to_write)
    {
        giveBack();
        const int flags =
            PyBUF_FORMAT | PyBUF_STRIDES | (to_write ? PyBUF_WRITABLE : 0);
        if (PyObject_GetBuffer(p_object, &m_view, flags) != 0) {
            PyErr_Clear();
            return false;
        }
        m_held = true;
        return true;
    }

    void giveBack()
    {
        if (m_held) {
            PyBuffer_Release(&m_view);
            m_held = false;
        }
    }

    /**
     * True if the memory is one row of doubles as C++ reads them: one
     * dimension, items of the machine's own double type, one directly after
     * the other, at an address that a double may have.
     */
    bool isRowOfDoubles() const
    {
        if (!m_held || m_view.ndim != 1 || m_view.shape == NULL ||
            m_view.suboffsets != NULL ||
            m_view.itemsize != static_cast<Py_ssize_t>(sizeof(double)) ||
            !isDouble(m_view.format))
            return false;
        if (m_view.shape[0] < 0 ||
            m_view.len != m_view.shape[0]*m_view.itemsize)
            return false;
        if (m_view.shape[0] > 1 && m_view.strides != NULL &&
            m_view.strides[0] != m_view.itemsize)
            return false;
        return m_view.shape[0] == 0 || (m_view.buf != NULL &&
            reinterpret_cast<std::uintptr_t>(m_view.buf) % alignof(double)
                == 0);
    }

    /// Number of items of a row of doubles.
    std::size_t size() const
    {
        return static_cast<std::size_t>(m_view.shape[0]);
    }

    double* data() const { return static_cast<double*>(m_view.buf); }

private:
    LentMemory(const LentMemory&);
    LentMemory& operator=(const LentMemory&);

    /// The item type "d", alone or after the mark of the machine's own order.
    static bool isDouble(const char* format)
    {
        if (format == NULL)
            return false;
        if (format[0] == '@' || format[0] == '=')
            ++format;
        return format[0] == 'd' && format[1] == '\0';
    }

    Py_buffer m_view;
    bool m_held;
};

/**
 * The numbers of an array argument.  A numpy array whose memory is a row of
 * doubles (float64, items side by side) is read where it is.  A list, a tuple
 * and everything else (an array with a step, of another number type or byte
 * order, at an odd address, or of a class derived from numpy's, which may give
 * its items a meaning of its own) is read item by item into a copy.
 */
class Numbers
{
public:
    /**
     * @param sequence  the argument
     * @param needed    how many numbers the C++ function reads
     * @param function  name of the Python function, for the message
     * @param what      what the numbers are, for the message
     */
    Numbers(
        const NumberSequence& sequence, std::size_t needed,
        const char* function, const char* what)
        : mp_data(NULL), m_size(0)
    {
        PyObject* const p_object = sequence.ptr();

        if (!PyList_Check(p_object) && !PyTuple_Check(p_object) &&
            Py_TYPE(p_object) == numpyArrayType() &&
            m_memory.borrow(p_object, false))
        {
            if (m_memory.isRowOfDoubles()) {
                mp_data = m_memory.data();
                m_size = m_memory.size();
            } else {
                m_memory.giveBack();
            }
        }

        if (mp_data == NULL)
            readItems(p_object, function, what);

        if (m_size < needed)
            throw py::value_error((std::string(function) + ": " + what +
                " needs " + std::to_string(needed) + " values, " +
                std::to_string(m_size) + " given").c_str());
    }

    const double* data() const { return mp_data; }
    std::size_t size() const { return m_size; }

private:
    Numbers(const Numbers&);
    Numbers& operator=(const Numbers&);

    void readItems(PyObject* p_object, const char* function, const char* what)
    {
        // A list or tuple as it is, a new list of the items of anything else
        const py::object items = py::steal(PySequence_Fast(p_object, ""));
        if (!items.is_valid()) {
            PyErr_Clear();
            throw notNumbers(function, what);
        }

        m_size = static_cast<std::size_t>(
            PySequence_Fast_GET_SIZE(items.ptr()));
        double* p_values = m_small;
        if (m_size > sizeof(m_small)/sizeof(double)) {
            m_large.resize(m_size);
            p_values = m_large.data();
        }

        for (std::size_t i = 0; i < m_size; ++i) {
            PyObject* const p_item = PySequence_Fast_GET_ITEM(
                items.ptr(), static_cast<Py_ssize_t>(i));
            if (PyFloat_CheckExact(p_item)) {
                p_values[i] = PyFloat_AS_DOUBLE(p_item);
                continue;
            }

            // An item that is not a float is asked for its value, and may
            // change the list while it answers
            p_values[i] = PyFloat_AsDouble(p_item);
            if (p_values[i] == -1.0 && PyErr_Occurred()) {
                PyErr_Clear();
                throw notNumbers(function, what);
            }
            if (static_cast<std::size_t>(
                    PySequence_Fast_GET_SIZE(items.ptr())) != m_size)
                throw notNumbers(function, what);
        }

        mp_data = p_values;
    }

    static py::builtin_exception notNumbers(
        const char* function, const char* what)
    {
        return py::type_error((std::string(function) + ": " + what +
            " must be numbers").c_str());
    }

    LentMemory m_memory;
    const double* mp_data;
    std::size_t m_size;
    double m_small [32];
    std::vector<double> m_large;
};

/**
 * A new numpy array of doubles, all zero, which a C++ function fills through
 * data().  array() hands it to Python.
 */
class Result
{
public:
    explicit Result(std::size_t size)
        : m_array(py::handle(numpyZeros())(size))
    {
        if (!m_memory.borrow(m_array.ptr(), true) ||
            !m_memory.isRowOfDoubles() || m_memory.size() != size)
            throw std::runtime_error(
                "numpy.zeros did not give a writable row of " +
                std::to_string(size) + " doubles");
    }

    double* data() { return m_memory.data(); }
    std::size_t size() const { return m_memory.size(); }

    NumberArray array()
    {
        m_memory.giveBack();
        return py::steal<NumberArray>(m_array.release());
    }

private:
    Result(const Result&);
    Result& operator=(const Result&);

    py::object m_array;
    LentMemory m_memory;
};

} // namespace pyarrays

#endif // PY_ARRAYS_H
