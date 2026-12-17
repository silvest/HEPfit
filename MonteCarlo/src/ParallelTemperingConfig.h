#ifndef HEPFIT_PARALLEL_TEMPERING_CONFIG_H
#define HEPFIT_PARALLEL_TEMPERING_CONFIG_H

#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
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
///
/// Gap filling in hot replicas (requires ParallelTempering true): tempering flattens only
/// the likelihood, so the gaps of flat_intervals priors stay empty at every temperature.
///   PTGapFillWeights w0:w1:...      one weight per PTTemperatures entry: at temperature index t
///                                   a filled parameter has, inside the gaps between its
///                                   intervals, w_t times its density on the intervals. w0 must
///                                   be 0 (the cold chains keep the true prior), the weights must
///                                   lie in [0,1], not decrease, and include a positive one.
///   PTGapFillParameters n1 n2 ...   the parameters to fill (default: every free parameter whose
///                                   flat_intervals prior has two or more intervals in its range;
///                                   unequal widths are allowed). Requires PTGapFillWeights.
/// Hot replicas then cross between intervals through the gaps with ordinary local moves; a
/// state inside a gap moves to a colder temperature with the weight ratio as extra factor, and
/// never reaches T = 1. Gap points are evaluated by the MPI workers with code 6 (likelihood
/// alone). Statistics go to <ROOT prefix>_pt_gap_fill.csv.
///
/// Mode jumps ("darting") between known modes, with or without parallel tempering:
///   ModeJumpLibrary <file>          BAT mode-jump library (bat_MPI diagnostics/build_mode_library.py
///                                   writes one from earlier chains); enables the move
///   ModeJumpProbability <p>         jump attempts per sweep and replica, in (0,1) (default 0.1).
///                                   Requires ModeJumpLibrary.
///   ModeJumpRegions exclusive|nearest  which states a mode owns: those in its dart alone
///                                   (default), or those in its dart closer (in whitened
///                                   distance) to it than to every other dart containing them;
///                                   in many dimensions overlapping darts are common, and nearest
///                                   leaves fewer states unable to jump. Requires ModeJumpLibrary.
/// A replica inside the dart (whitened ellipsoid) of one library mode alone proposes the point
/// with the same whitened coordinate in another mode, drawn uniformly, and accepts it with the
/// Metropolis ratio at its temperature times the Jacobian; detailed balance holds for any
/// library. Statistics go to <ROOT prefix>_pt_mode_jumps.csv and _pt_mode_occupancy.csv.
///
/// Proposal coordinates, with or without parallel tempering:
///   ProposalTransform log|logit n1 n2 ...  local moves of these parameters step in t = log x, or in
///                                   t = log((x - min)/(max - x)) between the parameter's limits,
///                                   and the acceptance includes the Jacobian dx/dt: the posterior
///                                   and every output stay in x. logit suits a posterior pressed
///                                   against a bound (it moves the bound to infinity, so no step
///                                   leaves the range); log turns products of positive parameters
///                                   into sums. Repeat the key for more parameters, each listed
///                                   once. Not for flat_intervals parameters nor for the parameters
///                                   of a ModeJumpLibrary; log needs a lower
///                                   limit >= 0. The multivariate proposal learns its covariance
///                                   in t, so a proposal cache (SaveProposal) records the
///                                   transforms and is loaded only by a run with the same ones.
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
    std::vector<double> gapFillWeights;         // empty: gap filling off
    std::vector<std::string> gapFillParameters; // empty: every eligible parameter
    std::string modeJumpLibrary;                // empty: mode jumps off
    double modeJumpProbability = 0.1;
    bool modeJumpNearest = false;               // ModeJumpRegions nearest
    bool hasModeJumpOptions = false;
    std::vector<std::pair<std::string, bool> > proposalTransforms; // name, true: logit, false: log

    /// Values of a list option, separated by blanks, commas or colons.
    static std::vector<double> ParseNumbers(const std::string& key, std::string line)
    {
        for (char& c : line) if (c == ',' || c == ':') c = ' ';
        std::istringstream values(line);
        std::vector<double> numbers;
        std::string value;
        while (values >> value) {
            std::size_t used = 0;
            double number;
            try { number = std::stod(value, &used); }
            catch (const std::exception&) { throw std::runtime_error("Invalid " + key + " value: " + value); }
            if (used != value.size() || !std::isfinite(number))
                throw std::runtime_error("Invalid " + key + " value: " + value);
            numbers.push_back(number);
        }
        return numbers;
    }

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
                key != "IntervalJumpMap" && key != "PTGapFillWeights" && key != "PTGapFillParameters" &&
                key != "ModeJumpLibrary" && key != "ModeJumpProbability" && key != "ModeJumpRegions" &&
                key != "ProposalTransform") return false;
        if (key == "ProposalTransform") {
            std::string kind, name;
            if (!(input >> kind) || (kind != "log" && kind != "logit"))
                throw std::runtime_error("ProposalTransform must be followed by log or logit and parameter names.");
            bool any = false;
            while (input >> name) {
                for (const auto& t : proposalTransforms)
                    if (t.first == name)
                        throw std::runtime_error("ProposalTransform lists parameter " + name + " twice.");
                proposalTransforms.emplace_back(name, kind == "logit");
                any = true;
            }
            if (!any) throw std::runtime_error("ProposalTransform " + kind + " needs parameter names.");
            return true;
        }
        if (key == "PTTemperatures") {
            std::getline(input, line);
            temperatures = ParseNumbers(key, line);
            if (temperatures.empty()) throw std::runtime_error("PTTemperatures needs a temperature ladder.");
        } else if (key == "PTGapFillWeights") {
            std::getline(input, line);
            gapFillWeights = ParseNumbers(key, line);
            if (gapFillWeights.empty()) throw std::runtime_error("PTGapFillWeights needs one weight per temperature.");
        } else if (key == "PTGapFillParameters") {
            gapFillParameters.clear();
            while (input >> value) gapFillParameters.push_back(value);
            if (gapFillParameters.empty()) throw std::runtime_error("PTGapFillParameters needs parameter names.");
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
            } else if (key == "ModeJumpProbability") {
                std::size_t used = 0;
                try { modeJumpProbability = std::stod(value, &used); }
                catch (const std::exception&) { throw std::runtime_error("Invalid ModeJumpProbability."); }
                if (used != value.size() || !std::isfinite(modeJumpProbability) ||
                        modeJumpProbability <= 0. || modeJumpProbability >= 1.)
                    throw std::runtime_error("ModeJumpProbability must be in (0,1).");
                hasModeJumpOptions = true;
            } else if (key == "ModeJumpLibrary") {
                modeJumpLibrary = value;
            } else if (key == "ModeJumpRegions") {
                if (value != "exclusive" && value != "nearest")
                    throw std::runtime_error("ModeJumpRegions must be exclusive or nearest.");
                modeJumpNearest = value == "nearest";
                hasModeJumpOptions = true;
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
        if (hasModeJumpOptions && modeJumpLibrary.empty())
            throw std::runtime_error("ModeJumpProbability and ModeJumpRegions require ModeJumpLibrary.");
        if (!gapFillParameters.empty() && gapFillWeights.empty())
            throw std::runtime_error("PTGapFillParameters requires PTGapFillWeights.");
        if (!gapFillWeights.empty() && !enabled)
            throw std::runtime_error("PTGapFillWeights requires ParallelTempering true.");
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
        if (!gapFillWeights.empty()) {
            if (gapFillWeights.size() != temperatures.size())
                throw std::runtime_error("PTGapFillWeights needs one weight per PTTemperatures entry.");
            if (gapFillWeights.front() != 0.)
                throw std::runtime_error("PTGapFillWeights must start with 0: the cold chains keep the true prior.");
            bool positive = false;
            for (std::size_t i = 0; i < gapFillWeights.size(); ++i) {
                if (gapFillWeights[i] < 0. || gapFillWeights[i] > 1.)
                    throw std::runtime_error("PTGapFillWeights must lie in [0,1].");
                if (i && gapFillWeights[i] < gapFillWeights[i-1])
                    throw std::runtime_error("PTGapFillWeights must not decrease along the ladder.");
                positive |= gapFillWeights[i] > 0.;
            }
            if (!positive)
                throw std::runtime_error("PTGapFillWeights needs a positive weight; remove it to disable gap filling.");
        }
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
