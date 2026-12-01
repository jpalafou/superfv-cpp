#include "array.hpp"

#include <cstddef>
#include <stdexcept>
#include "common.hpp"

// ArrayBase implementation

ArrayBase::ArrayBase(std::size_t n1, std::size_t n2, std::size_t n3, std::size_t n4) : nvars(n1), nx(n2), ny(n3), nz(n4) {}

std::size_t ArrayBase::get_nvars() const {return nvars;}
std::size_t ArrayBase::get_nx() const {return nx;}
std::size_t ArrayBase::get_ny() const {return ny;}
std::size_t ArrayBase::get_nz() const {return nz;}
std::size_t ArrayBase::get_ndim() const {
    if (nz > 1) {return 4;}
    if (ny > 1) {return 3;}
    return 2;
};

// ArrayT constructors

template<typename T>
ArrayT<T>::ArrayT() :
    ArrayBase{ 0,  0,  0,  0}
{}

template<typename T>
ArrayT<T>::ArrayT(std::size_t n1) :
    ArrayBase{n1,  1,  1,  1}, data(n1)
{}

template<typename T>
ArrayT<T>::ArrayT(std::size_t n1, std::size_t n2) : 
    ArrayBase{n1, n2,  1,  1}, data(n1 * n2)
{}

template<typename T>
ArrayT<T>::ArrayT(std::size_t n1, std::size_t n2, std::size_t n3) : 
    ArrayBase{n1, n2, n3,  1}, data(n1 * n2 * n3)
{}

template<typename T>
ArrayT<T>::ArrayT(std::size_t n1, std::size_t n2, std::size_t n3, std::size_t n4) : 
    ArrayBase{n1, n2, n3, n4},  data(n1 * n2 * n3 * n4)
{}

// ArrayT element references

template<typename T>
T& ArrayT<T>::operator()(std::size_t v) {return data[v];}

template<typename T>
T& ArrayT<T>::operator()(std::size_t v, std::size_t i) {
    return data[(v * nx) + i];
}

template<typename T>
T& ArrayT<T>::operator()(std::size_t v, std::size_t i, std::size_t j) {
    return data[(v * nx * ny) + (i * ny) + j];
}

template<typename T>
T& ArrayT<T>::operator()(std::size_t v, std::size_t i, std::size_t j, std::size_t k) {
    return data[(v * nx * ny * nz) + (i * ny * nz) + (j * nz) + k];
}

// ArrayT const element references

template<typename T>
const T& ArrayT<T>::operator()(std::size_t v) const {return data[v];}

template<typename T>
const T& ArrayT<T>::operator()(std::size_t v, std::size_t i) const {
    return data[(v * nx) + i];
}

template<typename T>
const T& ArrayT<T>::operator()(std::size_t v, std::size_t i, std::size_t j) const {
    return data[(v * nx * ny) + (i * ny) + j];
}

template<typename T>
const T& ArrayT<T>::operator()(std::size_t v, std::size_t i, std::size_t j, std::size_t k) const {
    return data[(v * nx * ny * nz) + (i * ny * nz) + (j * nz) + k];
}

// ArrayT fill

template<typename T>
void ArrayT<T>::fill(T value) {for (T& element : data) {element = value;}}

// ArrayBase and ArrayT function implementations

bool has_same_shape(const ArrayBase& arr1, const ArrayBase& arr2) {
    if (arr1.get_nvars() != arr2.get_nvars()) {return false;}
    if (arr1.get_nx()    != arr2.get_nx()   ) {return false;}
    if (arr1.get_ny()    != arr2.get_ny()   ) {return false;}
    if (arr1.get_nz()    != arr2.get_nz()   ) {return false;}
    return true;
}

bool has_same_ndim(const ArrayBase& arr1, const ArrayBase& arr2) {return arr1.get_ndim() == arr2.get_ndim();}

template<typename T>
ArrayT<T> get_empty_copy(const ArrayT<T>& arr) {return ArrayT<T>(arr.get_nvars(), arr.get_nx(), arr.get_ny(), arr.get_nz());}

template<typename T>
void copy_contents(const ArrayT<T>& arr1, ArrayT<T>& arr2) {
    if (!has_same_shape(arr1, arr2)) {throw std::invalid_argument("arr1 and arr2 must have same shape.");}
    for (size_t v = 0; v < arr1.get_nvars(); v++) {
        for (size_t i = 0; i < arr1.get_nx(); i++) {
            for (size_t j = 0; j < arr1.get_ny(); j++) {
                for (size_t k = 0; k < arr1.get_nz(); k++) {
                    arr2(v, i, j, k) = arr1(v, i, j, k);
                }
            }
        }
    }
}

// template definitions
template class ArrayT<        Real>;
template class ArrayT<unsigned int>;

template ArrayT<        Real> get_empty_copy<        Real>(const ArrayT<        Real>&);
template ArrayT<unsigned int> get_empty_copy<unsigned int>(const ArrayT<unsigned int>&);

template void copy_contents<        Real>(const ArrayT<        Real>&, ArrayT<        Real>&);
template void copy_contents<unsigned int>(const ArrayT<unsigned int>&, ArrayT<unsigned int>&);