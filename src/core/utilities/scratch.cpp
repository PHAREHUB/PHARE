#include "scratch.hpp"

#include <algorithm>
#include <memory>
#include <vector>

namespace PHARE::core
{
namespace
{
    template<typename T>
    struct Buffer
    {
        std::unique_ptr<T[]> data;
        std::size_t capacity = 0;
        bool held            = false;
    };

    template<typename T>
    thread_local std::vector<Buffer<T>> pool;

    template<typename T>
    void clean() noexcept
    {
        for (auto& buffer : pool<T>)
            if (!buffer.held)
                buffer = Buffer<T>{};
    }
} // namespace


template<scratch_type T>
Scratch<T>::Scratch(std::size_t const size)
    : size_{size}
{
    auto& buffers = pool<T>;

    auto it = std::ranges::find(buffers, false, &Buffer<T>::held);
    if (it == buffers.end())
        it = buffers.emplace(it);

    if (!it->data || it->capacity < size)
    {
        it->data.reset();
        it->capacity = 0;
        it->data     = std::make_unique_for_overwrite<T[]>(size);
        it->capacity = size;
    }

    it->held = true;
    data_    = it->data.get();
    slot_    = static_cast<std::size_t>(it - buffers.begin());
}


template<scratch_type T>
Scratch<T>::~Scratch()
{
    pool<T>[slot_].held = false;
}


template<scratch_type T>
std::size_t scratch_capacity() noexcept
{
    std::size_t capacity = 0;
    for (auto const& buffer : pool<T>)
        capacity += buffer.capacity;
    return capacity;
}


void clean_scratch() noexcept
{
    clean<double>();
    clean<float>();
    clean<int>();
    clean<std::size_t>();
}


template class Scratch<double>;
template class Scratch<float>;
template class Scratch<int>;
template class Scratch<std::size_t>;

template std::size_t scratch_capacity<double>() noexcept;
template std::size_t scratch_capacity<float>() noexcept;
template std::size_t scratch_capacity<int>() noexcept;
template std::size_t scratch_capacity<std::size_t>() noexcept;

} // namespace PHARE::core
