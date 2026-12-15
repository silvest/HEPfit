#ifndef HEPFIT_PARALLEL_TEMPERING_CONFIG_H
#define HEPFIT_PARALLEL_TEMPERING_CONFIG_H

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/// Order-independent PT options, shared by the runtime parser and regression tests.
///
/// Interval jumps (sign flips) for parameters with `flat_intervals` priors are parsed
/// here too, although they also work without parallel tempering:
///   IntervalJump true|false         enable BAT's interval-jump Metropolis move (default false)
///   IntervalJumpProbability <p>     jump attempts per sweep and replica, in (0,1) (default 0.1);
///                                   1 is excluded, as in BAT: deterministic flips can alias with NLag
///   IntervalJumpMaxBlock <n>        parameters moved together: 1..n, drawn uniformly (default 1)
///   IntervalJumpMap mirror|translate  x -> a_j + (b_k - x), i.e. c -> -c for +-[a,b] (default),
///                                   or x -> a_j + (x - a_k)
/// Every replica, at every temperature and in every phase (prerun, settling, production),
/// attempts a jump with the given probability after its local moves: a uniform block of
/// eligible parameters, each moved to the corresponding point of another of its intervals
/// (drawn uniformly), accepted with the Metropolis ratio at the replica's temperature.
/// Eligible parameters have two or more intervals within their limits, all of equal width,
/// so the proposal is symmetric; unequal widths are rejected when the run is configured.
/// The other keys require IntervalJump true.
struct HEPfitPTConfig {
    bool enabled = false;
    bool diagnostics = true;
    unsigned swapInterval = 10;
    std::vector<double> temperatures;
    bool hasSwapInterval = false;
    bool adaptTemperatures = false, hasAdaptOptions = false;
    unsigned adaptInterval = 1000, adaptRounds = 4;
    double adaptDamping = 0.5;
    bool reseed = false, hasReseedOptions = false;
    double reseedThreshold = 10.;
    unsigned reseedMinSwaps = 20;
    bool intervalJump = false, hasIntervalJumpOptions = false, intervalJumpTranslate = false;
    double intervalJumpProbability = 0.1;
    unsigned intervalJumpMaxBlock = 1;

    /// Return false for a normal HEPfit option, true for a consumed PT option.
    bool ParseLine(std::string line)
    {
        line = line.substr(0, line.find('#'));
        std::istringstream input(line);
        std::string key, value, extra;
        input >> key;
        if (key != "ParallelTempering" && key != "PTTemperatures" &&
                key != "PTSwapInterval" && key != "PTDiagnostics" && key != "PTAdaptTemperatures" &&
                key != "PTAdaptInterval" && key != "PTAdaptRounds" && key != "PTAdaptDamping" &&
                key != "PTReseed" && key != "PTReseedThreshold" && key != "PTReseedMinSwaps" &&
                key != "IntervalJump" && key != "IntervalJumpProbability" && key != "IntervalJumpMaxBlock" &&
                key != "IntervalJumpMap") return false;
        if (key == "PTTemperatures") {
            std::getline(input, line);
            for (char& c : line) if (c == ',' || c == ':') c = ' ';
            std::istringstream values(line);
            temperatures.clear();
            while (values >> value) {
                std::size_t used = 0;
                double temperature;
                try { temperature = std::stod(value, &used); }
                catch (const std::exception&) { throw std::runtime_error("Invalid PTTemperatures value: " + value); }
                if (used != value.size() || !std::isfinite(temperature))
                    throw std::runtime_error("Invalid PTTemperatures value: " + value);
                temperatures.push_back(temperature);
            }
            if (temperatures.empty()) throw std::runtime_error("PTTemperatures needs a temperature ladder.");
        } else {
            if (!(input >> value) || (input >> extra))
                throw std::runtime_error(key + " requires exactly one value.");
            if (key == "PTAdaptDamping") {
                std::size_t used = 0;
                try { adaptDamping = std::stod(value, &used); }
                catch (const std::exception&) { throw std::runtime_error("Invalid PTAdaptDamping."); }
                if (used != value.size() || !std::isfinite(adaptDamping) || adaptDamping <= 0. || adaptDamping > 1.)
                    throw std::runtime_error("PTAdaptDamping must be in (0,1].");
                hasAdaptOptions = true;
            } else if (key == "PTReseedThreshold") {
                std::size_t used = 0;
                try { reseedThreshold = std::stod(value, &used); }
                catch (const std::exception&) { throw std::runtime_error("Invalid PTReseedThreshold."); }
                if (used != value.size() || !std::isfinite(reseedThreshold) || reseedThreshold <= 0.)
                    throw std::runtime_error("PTReseedThreshold must be finite and positive.");
                hasReseedOptions = true;
            } else if (key == "IntervalJumpProbability") {
                std::size_t used = 0;
                try { intervalJumpProbability = std::stod(value, &used); }
                catch (const std::exception&) { throw std::runtime_error("Invalid IntervalJumpProbability."); }
                if (used != value.size() || !std::isfinite(intervalJumpProbability) ||
                        intervalJumpProbability <= 0. || intervalJumpProbability >= 1.)
                    throw std::runtime_error("IntervalJumpProbability must be in (0,1).");
                hasIntervalJumpOptions = true;
            } else if (key == "IntervalJumpMap") {
                if (value != "mirror" && value != "translate")
                    throw std::runtime_error("IntervalJumpMap must be mirror or translate.");
                intervalJumpTranslate = value == "translate";
                hasIntervalJumpOptions = true;
            } else if (key == "PTSwapInterval" || key == "PTAdaptInterval" || key == "PTAdaptRounds" ||
                       key == "PTReseedMinSwaps" || key == "IntervalJumpMaxBlock") {
                if (value.find_first_not_of("0123456789") != std::string::npos)
                    throw std::runtime_error(key + " must be a positive integer.");
                unsigned long interval;
                try { interval = std::stoul(value); }
                catch (const std::exception&) { throw std::runtime_error("Invalid " + key); }
                const unsigned long limit = key == "PTAdaptRounds" ? 30 :
                    (key == "PTAdaptInterval" ? std::numeric_limits<int>::max() : std::numeric_limits<unsigned>::max());
                if (!interval || interval > limit) throw std::runtime_error("Invalid " + key);
                if (key == "PTSwapInterval") { swapInterval = static_cast<unsigned>(interval); hasSwapInterval = true; }
                else if (key == "PTReseedMinSwaps") { reseedMinSwaps = static_cast<unsigned>(interval); hasReseedOptions = true; }
                else if (key == "IntervalJumpMaxBlock") { intervalJumpMaxBlock = static_cast<unsigned>(interval); hasIntervalJumpOptions = true; }
                else { (key == "PTAdaptInterval" ? adaptInterval : adaptRounds) = static_cast<unsigned>(interval); hasAdaptOptions = true; }
            } else {
                if (value != "true" && value != "false")
                    throw std::runtime_error(key + " must be true or false.");
                if (key == "ParallelTempering") enabled = value == "true";
                else if (key == "PTAdaptTemperatures") adaptTemperatures = value == "true";
                else if (key == "PTReseed") reseed = value == "true";
                else if (key == "IntervalJump") intervalJump = value == "true";
                else diagnostics = value == "true";
            }
        }
        return true;
    }

    void Validate() const
    {
        if (hasAdaptOptions && !adaptTemperatures)
            throw std::runtime_error("PTAdaptInterval/PTAdaptRounds/PTAdaptDamping require PTAdaptTemperatures true.");
        if (adaptTemperatures && (!enabled || temperatures.size() < 3))
            throw std::runtime_error("PTAdaptTemperatures requires ParallelTempering true and at least three temperatures.");
        if (hasReseedOptions && !reseed)
            throw std::runtime_error("PTReseedThreshold/PTReseedMinSwaps require PTReseed true.");
        if (reseed && !enabled)
            throw std::runtime_error("PTReseed requires ParallelTempering true.");
        if (hasIntervalJumpOptions && !intervalJump)
            throw std::runtime_error("IntervalJumpProbability/IntervalJumpMaxBlock/IntervalJumpMap require IntervalJump true.");
        if (!enabled) {
            if (!temperatures.empty() || hasSwapInterval)
                throw std::runtime_error("PTTemperatures/PTSwapInterval require ParallelTempering true.");
            return;
        }
        if (temperatures.size() < 2 || temperatures.front() != 1.)
            throw std::runtime_error("PTTemperatures must contain at least two temperatures, starting at 1.");
        for (std::size_t i = 0; i < temperatures.size(); ++i)
            if (!std::isfinite(temperatures[i]) || (i && temperatures[i] <= temperatures[i-1]))
                throw std::runtime_error("PTTemperatures must be finite and strictly increasing from 1.");
    }

    void ValidateAdaptation(bool staged, bool fixedProposal, unsigned settling, unsigned budget,
                            unsigned factorized, unsigned check, bool joint) const
    {
        Validate();
        // Reseeding acts only between adaptive prerun windows; a fixed proposal has none.
        if (reseed && fixedProposal)
            throw std::runtime_error("PTReseed acts only during an adaptive prerun; with LoadProposal set ResumeProposalAdaptation true or remove PTReseed.");
        if (!adaptTemperatures) return;
        if (!staged || fixedProposal || !settling)
            throw std::runtime_error("PTAdaptTemperatures requires PreRunPolicy staged, positive SettlingSweeps and an adaptive prerun.");
        const unsigned long long total = static_cast<unsigned long long>(adaptInterval)*((1ULL << adaptRounds)-1);
        const unsigned long long last = total > (joint ? factorized : 0) ? total : (joint ? factorized : 0);
        if (!check || last+check > budget || adaptInterval < swapInterval)
            throw std::runtime_error("PTAdaptTemperatures batches must include exchanges and leave a full proposal-check window on the final ladder within PrerunMaxIter.");
    }
};
#endif
