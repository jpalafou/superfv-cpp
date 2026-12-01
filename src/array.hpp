#pragma once
#include <cstddef>
#include <vector>
#include "common.hpp"

class ArrayBase {
    public:
        ArrayBase(std::size_t n1, std::size_t n2, std::size_t n3, std::size_t n4);
        std::size_t get_nvars() const;
        std::size_t get_nx() const;
        std::size_t get_ny() const;
        std::size_t get_nz() const;
        std::size_t get_ndim() const;
    protected:
        std::size_t nvars, nx, ny, nz;
};

template<typename T>
class ArrayT : public ArrayBase {
    public:
        ArrayT();
        ArrayT(std::size_t n1);
        ArrayT(std::size_t n1, std::size_t n2);
        ArrayT(std::size_t n1, std::size_t n2, std::size_t n3);
        ArrayT(std::size_t n1, std::size_t n2, std::size_t n3, std::size_t n4);
        T& operator()(std::size_t v);
        T& operator()(std::size_t v, std::size_t i);
        T& operator()(std::size_t v, std::size_t i, std::size_t j);
        T& operator()(std::size_t v, std::size_t i, std::size_t j, std::size_t k);
        const T& operator()(std::size_t v) const;
        const T& operator()(std::size_t v, std::size_t i) const;
        const T& operator()(std::size_t v, std::size_t i, std::size_t j) const;
        const T& operator()(std::size_t v, std::size_t i, std::size_t j, std::size_t k) const;
        void fill(T value);
    private:
        std::vector<T> data;
};

bool has_same_shape(const ArrayBase& arr1, const ArrayBase& arr2);

bool has_same_ndim(const ArrayBase& arr1, const ArrayBase& arr2);

template<typename T>
ArrayT<T> get_empty_copy(const ArrayT<T>& arr);

template<typename T>
void copy_contents(const ArrayT<T>& arr1, ArrayT<T>& arr2);

using Array = ArrayT<Real>;
using uintArray = ArrayT<unsigned int>;