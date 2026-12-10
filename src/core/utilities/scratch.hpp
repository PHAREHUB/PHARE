#ifndef PHARE_CORE_UTILITIES_SCRATCH_HPP
#define PHARE_CORE_UTILITIES_SCRATCH_HPP

#include <algorithm>
#include <cstddef>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace PHARE::core
{
namespace detail
{
    // Use this instead of a vector to easily make default init allocations.
    template<typename T>
    struct Buffer
    {
        std::unique_ptr<T[]> data;
        std::size_t capacity;
    };
} // namespace detail


// Allows to request a temporary working space with the required size. Under the hood, it manages a
// pool of reusable buffers to minimize repeated allocations/deallocations.
template<typename T>
class Scratch
{
public:
    explicit Scratch(std::size_t const size)
        : buffer_{take_(size)}
        , size_{size}
    {
    }

    ~Scratch() { buffer_pool_.push_back(std::move(buffer_)); }

    Scratch(Scratch const&)            = delete;
    Scratch& operator=(Scratch const&) = delete;

    T* data() { return buffer_.data.get(); }
    std::size_t size() const { return size_; }
    std::span<T> span() { return {buffer_.data.get(), size_}; }

    static void clean() noexcept { buffer_pool_.clear(); }

    // getters for tests
    static std::size_t pool_size() noexcept { return buffer_pool_.size(); }
    static std::size_t pool_capacity() noexcept { return buffer_pool_.capacity(); }

private:
    // hands the smallest free buffer whose capacity >= size if possible; otherwise the smallest
    // free buffer (if any) is dropped and a new buffer
    // of size values, left uninitialized for trivial types, is made.
    static detail::Buffer<T> take_(std::size_t size);

    // the buffer associated with the current Scratch's instanciation.
    detail::Buffer<T> buffer_;
    // the size requested at construction, that can differ from the buffer_'s capacity.
    std::size_t size_;
    // this thread's buffer pool
    static inline thread_local std::vector<detail::Buffer<T>> buffer_pool_;
};


template<typename T>
detail::Buffer<T> Scratch<T>::take_(std::size_t size)
{
    auto bestFit = buffer_pool_.end();

    // look for the smallest buffer bigger than the requested size
    for (auto it = buffer_pool_.begin(); it != buffer_pool_.end(); ++it)
        if (it->capacity >= size
            && (bestFit == buffer_pool_.end() || it->capacity <= bestFit->capacity))
            bestFit = it;

    // if it exists, remove it from the pool and returns it
    if (bestFit != buffer_pool_.end())
    {
        auto buffer = std::move(*bestFit);
        buffer_pool_.erase(bestFit);
        return buffer;
    }

    // no buffer fits, a new one is going to be returned
    if (buffer_pool_.empty())
        // make room for the newly created buffer when it will be brought back in the pool
        buffer_pool_.reserve(buffer_pool_.capacity() + 1);
    else
        // all too small: the smallest is dropped and a new one is made
        buffer_pool_.erase(
            std::ranges::min_element(buffer_pool_, {}, &detail::Buffer<T>::capacity));

    // no-fill allocation for efficiency.
    return {std::make_unique_for_overwrite<T[]>(size), size};
}


template<typename... Ts>
void clean_scratch() noexcept
{
    (Scratch<Ts>::clean(), ...);
}

} // namespace PHARE::core

#endif /* PHARE_CORE_UTILITIES_SCRATCH_HPP */
