#ifndef PHARE_CORE_UTILITIES_SCRATCH_HPP
#define PHARE_CORE_UTILITIES_SCRATCH_HPP

#include <concepts>
#include <cstddef>
#include <span>

namespace PHARE::core
{
template<typename T>
concept scratch_type = std::same_as<T, double> || std::same_as<T, float> || std::same_as<T, int>
                       || std::same_as<T, std::size_t>;


// A temporary array, rather than static vectors per class or function: size values of T of
// unspecified content, taken from this thread's pool of T buffers and given back by the
// destructor. Nested handles get distinct buffers. A pool buffer only grows, clean_scratch() frees
// those not held. The pools are defined in scratch.cpp, for the types of scratch_type only, so a
// thread has one per type and linked phare_core: a single one if phare_core is shared, otherwise
// one per module linking it, of which only the running simulator's is used.
template<scratch_type T>
class Scratch
{
public:
    explicit Scratch(std::size_t size);
    ~Scratch();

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

extern template class Scratch<double>;
extern template class Scratch<float>;
extern template class Scratch<int>;
extern template class Scratch<std::size_t>;

void clean_scratch() noexcept;

// values of T allocated in this thread's pool
template<scratch_type T>
std::size_t scratch_capacity() noexcept;

} // namespace PHARE::core

#endif /* PHARE_CORE_UTILITIES_SCRATCH_HPP */
