#ifndef PHARE_CORE_UTILITIES_SCRATCH_HPP
#define PHARE_CORE_UTILITIES_SCRATCH_HPP

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <memory>
#include <span>
#include <vector>

namespace PHARE::core
{
namespace detail
{
    template<typename T>
    struct ScratchBuffer
    {
        std::unique_ptr<T[]> data;
        std::size_t capacity = 0;
        bool held            = false;
    };

    template<typename T>
    inline thread_local std::vector<ScratchBuffer<T>> scratch_pool;
} // namespace detail


// A temporary array, rather than static vectors per class or function: size values of T of
// unspecified content, taken from this thread's pool of T buffers and given back by the
// destructor. It takes the first free buffer big enough, otherwise grows the first free one. Nested
// handles get distinct buffers. A pool buffer only grows, clean_scratch<T>() frees those not held.
template<typename T>
class Scratch
{
public:
    explicit Scratch(std::size_t const size)
        : size_{size}
    {
        auto& pool = detail::scratch_pool<T>;

        auto it = std::ranges::find_if(pool, [size](auto const& buffer) {
            return !buffer.held && buffer.data && buffer.capacity >= size;
        });
        if (it == pool.end())
            it = std::ranges::find(pool, false, &detail::ScratchBuffer<T>::held);
        if (it == pool.end())
            it = pool.emplace(it);

        if (!it->data || it->capacity < size)
        {
            it->data.reset();
            it->capacity = 0;
            it->data     = std::make_unique_for_overwrite<T[]>(size);
            it->capacity = size;
        }

        it->held = true;
        data_    = it->data.get();
        slot_    = static_cast<std::size_t>(std::distance(pool.begin(), it));
    }

    ~Scratch() { detail::scratch_pool<T>[slot_].held = false; }

    Scratch(Scratch const&)            = delete;
    Scratch& operator=(Scratch const&) = delete;

    T* data() { return data_; }
    std::size_t size() const { return size_; }
    std::span<T> span() { return {data_, size_}; }

private:
    T* data_;
    std::size_t size_;
    std::size_t slot_;
};


template<typename... Ts>
void clean_scratch() noexcept
{
    auto const clean = []<typename T>() {
        for (auto& buffer : detail::scratch_pool<T>)
            if (!buffer.held)
                buffer = detail::ScratchBuffer<T>{};
    };
    (clean.template operator()<Ts>(), ...);
}


// values of T allocated in this thread's pool
template<typename T>
std::size_t scratch_capacity() noexcept
{
    std::size_t capacity = 0;
    for (auto const& buffer : detail::scratch_pool<T>)
        capacity += buffer.capacity;
    return capacity;
}

} // namespace PHARE::core

#endif /* PHARE_CORE_UTILITIES_SCRATCH_HPP */
