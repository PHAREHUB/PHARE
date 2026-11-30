#ifndef PHARE_CORE_UTILITIES_TIMESTAMPS_HPP
#define PHARE_CORE_UTILITIES_TIMESTAMPS_HPP

#include "core/def.hpp"
#include "core/utilities/strings.hpp"

#include "initializer/data_provider.hpp"

#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>


namespace PHARE::core
{

enum class TimeStepType : std::uint8_t { constant, adaptive };


// Returns the dt such that start + dt, rounded to a double, equals end bit-wise.
inline double dt_between(double const start, double const end)
{
    // a step must move the clock forward
    if (!(end > start))
        throw std::runtime_error("dt_between: end " + to_string_exact(end) + " is not after start "
                                 + to_string_exact(start));

    auto constexpr inf = std::numeric_limits<double>::infinity();

    // searches a dt such that start + dt == goal
    auto const solve = [&](double const goal) -> std::optional<double> {
        // first guess: when start >= goal / 2 the subtraction is exact (Sterbenz lemma)
        // and start + dt == goal at once; this covers every constant step and almost
        // every adaptive one
        auto dt = goal - start;
        // otherwise goal - start was rounded and start + dt may miss goal by an ulp;
        // each iteration corrects dt; a few suffice, 8 bounds the loop
        for (int iteration = 0; iteration < 8; ++iteration)
        {
            auto const landed = start + dt;
            if (landed == goal)
                return dt;
            // landed is close to goal (within a factor 2), so goal - landed is exact
            // (Sterbenz lemma): it is the miss, add it to dt
            auto const corrected = dt + (goal - landed);
            // if the miss is at most half an ulp of dt, adding it changes nothing:
            // move dt by one ulp towards goal instead
            dt = (corrected == dt) ? std::nextafter(dt, landed < goal ? inf : -inf) : corrected;
        }
        return std::nullopt;
    };

    // land exactly on end when some dt can
    if (auto const dt = solve(end))
        return *dt;
    // round-half-even tie: every start + dt near end falls halfway between two doubles
    // and rounds to the even one; end is odd so it is skipped, aim one ulp above it
    if (auto const dt = solve(std::nextafter(end, inf)))
        return *dt;

    throw std::runtime_error("dt_between: no dt goes from " + to_string_exact(start) + " to "
                             + to_string_exact(end));
}


inline bool reaches_target(double const time, double const target)
{
    return time == target
           or time == std::nextafter(target, std::numeric_limits<double>::infinity());
}


// What a time stamper needs to go on, after a restart, with the times the run it continues
// would have computed. Each stamper uses the fields it needs and leaves the others at zero.
struct TimeStamperState
{
    double origin       = 0; // constant dt: the time steps are counted from
    double dt           = 0; // constant dt
    std::size_t step    = 0; // constant dt: steps since origin
    double time         = 0; // adaptive dt: running sum
    double compensation = 0; // adaptive dt: low-order bits the running sum has lost
};


// Gives the time each step ends at. A constant dt and an adaptive one accumulate it differently,
// and a restarted run must accumulate it as the run it continues did, or the two runs take steps
// that differ in the last bit and part (PIC noise amplifies any difference).
struct ITimeStamper
{
    // the time the step of length new_dt ends at
    virtual double operator+=(double const& new_dt) noexcept = 0;

    // steps taken by this stamper, that is by this job
    NO_DISCARD virtual std::size_t steps() const noexcept = 0;

    NO_DISCARD virtual TimeStamperState state() const noexcept = 0;

    // goes on with a saved state when it continues to the restored time exactly (and, for a
    // constant dt, with the same dt), otherwise keeps counting from the restored time;
    // returns whether it went on with the saved state
    virtual bool resume(TimeStamperState const& saved, double const restored_time) noexcept = 0;

    virtual ~ITimeStamper() {}
};


// time = origin + dt * step: no error builds up, and the same step gives the same time
class ConstantTimeStamper : public ITimeStamper
{
public:
    ConstantTimeStamper(double const& dt, double const& init_time = 0)
        : dt_{dt}
        , origin_{init_time}
    {
    }

    double operator+=([[maybe_unused]] double const& new_dt) noexcept override
    {
        assert(dt_ == new_dt);
        ++steps_;
        return origin_ + dt_ * ++step_;
    }

    NO_DISCARD std::size_t steps() const noexcept override { return steps_; }

    NO_DISCARD TimeStamperState state() const noexcept override
    {
        return {.origin = origin_, .dt = dt_, .step = step_};
    }

    bool resume(TimeStamperState const& saved, double const restored_time) noexcept override
    {
        if (saved.dt != dt_ or saved.origin + saved.dt * saved.step != restored_time)
            return false;
        origin_ = saved.origin;
        step_   = saved.step;
        return true;
    }

private:
    double dt_         = 0;
    double origin_     = 0;
    std::size_t step_  = 0; // since origin_
    std::size_t steps_ = 0; // by this stamper
};

class KahanTimeStamper : public ITimeStamper
{
public:
    KahanTimeStamper(double const& dt, double const& init_time = 0)
        : dt_{dt}
        , last_time_(init_time)
        , error_compensation_(0.0)
    {
    }

    double operator+=(double const& new_dt) noexcept override
    {
        assert(new_dt > 0);
        dt_ = new_dt;
        ++steps_;

        // Kahan Summation Algorithm
        // 1. Subtract the accumulated floating-point error from the new increment
        double y = dt_ - error_compensation_;

        // 2. Add the corrected increment to the running total.
        // High-order bits are updated; low-order bits of 'y' may be lost here.
        double temp = last_time_ + y;

        // 3. Recover the exact low-order bits that were dropped in the addition
        error_compensation_ = (temp - last_time_) - y;

        // 4. Update the state
        return (last_time_ = temp);
    }

    NO_DISCARD std::size_t steps() const noexcept override { return steps_; }

    NO_DISCARD TimeStamperState state() const noexcept override
    {
        return {.time = last_time_, .compensation = error_compensation_};
    }

    bool resume(TimeStamperState const& saved, double const restored_time) noexcept override
    {
        if (saved.time != restored_time)
            return false;
        last_time_          = saved.time;
        error_compensation_ = saved.compensation;
        return true;
    }

private:
    double dt_                 = 0;
    double last_time_          = 0;
    double error_compensation_ = 0; // Tracks the lost bits
    std::size_t steps_         = 0;
};


struct TimeStamperFactory
{
    // init_time: the time the first step starts from, the restored time on a restart
    NO_DISCARD static std::unique_ptr<ITimeStamper> create(initializer::PHAREDict const& dict,
                                                           double const init_time = 0)
    {
        auto const& time_step_dict = dict["time_step"];
        if (cppdict::get_value(time_step_dict, "mode", TimeStepType::constant)
            == TimeStepType::adaptive)
            // dt_ vlaue at init is not important here: will be reset before the first step
            return std::make_unique<KahanTimeStamper>(0., init_time);

        assert(time_step_dict.contains("value"));
        if (!dict.contains("time_step_nbr"))
            throw std::runtime_error(
                "TimeStamperFactory: a constant time_step needs time_step_nbr");
        auto time_step = time_step_dict["value"].template to<double>();

        return std::make_unique<ConstantTimeStamper>(time_step, init_time);
    }
};


} // namespace PHARE::core

#endif /*PHARE_CORE_UTILITIES_TIMESTAMPS_H */
