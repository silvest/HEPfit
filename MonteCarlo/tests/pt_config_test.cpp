#include "ParallelTemperingConfig.h"
#include <iostream>
#include <initializer_list>
#include <string>
#include <vector>

static void check(bool condition) { if (!condition) throw std::runtime_error("PT config assertion failed"); }
static void reject(std::initializer_list<const char*> lines)
{
    bool failed = false;
    try {
        HEPfitPTConfig config;
        for (auto line : lines) config.ParseLine(line);
        config.Validate();
    } catch (const std::runtime_error&) { failed = true; }
    check(failed);
}
int main()
{
    HEPfitPTConfig config;
    check(!config.ParseLine("NChains 3"));
    check(config.ParseLine(" PTTemperatures 1:2:4,8 16 # ladder"));
    config.ParseLine("PTSwapInterval 7");
    config.ParseLine("PTDiagnostics false");
    config.ParseLine("ParallelTempering true");
    config.Validate();
    check(config.temperatures.size() == 5 && config.temperatures.back() == 16.);
    check(config.enabled && !config.diagnostics && config.swapInterval == 7);
    HEPfitPTConfig().Validate();
    reject({"ParallelTempering true"});
    reject({"ParallelTempering true", "PTTemperatures 1"});
    reject({"ParallelTempering true", "PTTemperatures 2 4"});
    reject({"ParallelTempering true", "PTTemperatures 1 4 2"});
    reject({"ParallelTempering true", "PTTemperatures 1 2 2"});
    reject({"PTTemperatures 1 2"});
    reject({"PTSwapInterval 10"});
    reject({"PTSwapInterval -1"});
    reject({"PTSwapInterval 0"});
    reject({"PTSwapInterval 1.5"});
    reject({"PTSwapInterval 9999999999999999999999999"});
    reject({"PTTemperatures 1 nan"});
    reject({"PTTemperatures 1 inf"});
    reject({"PTTemperatures 1 2junk"});
    reject({"PTTemperatures"});
    reject({"ParallelTempering yes"});
    reject({"PTDiagnostics true junk"});
    reject({"PTDiagnostics"});
    reject({"PTAdaptTemperatures yes"});
    reject({"PTAdaptTemperatures true"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTAdaptTemperatures true"});
    reject({"PTAdaptInterval 1"});
    reject({"PTAdaptInterval -1"});
    reject({"PTAdaptInterval 2147483648"});
    reject({"PTAdaptRounds 31"});
    reject({"PTAdaptRounds 1.5"});
    reject({"PTAdaptDamping 0"});
    reject({"PTAdaptDamping nan"});
    reject({"PTAdaptDamping 1.01"});
    config.ParseLine("PTAdaptTemperatures true");
    config.ParseLine("PTAdaptInterval 20");
    config.ParseLine("PTAdaptRounds 3");
    config.ParseLine("PTAdaptDamping .75");
    config.ValidateAdaptation(true, false, 5, 200, 150, 20, true);
    for (unsigned problem=0; problem<5; ++problem) {
        bool failed=false;
        try { config.ValidateAdaptation(problem!=0, problem==1, problem==2?0:5,
                                         problem==3?159:200, problem==4?190:150, 20, true); }
        catch (const std::runtime_error&) { failed=true; }
        check(failed);
    }
    // Prerun replica reseeding: off by default, PT only, adaptive prerun only.
    HEPfitPTConfig plain;
    check(!plain.reseed && plain.reseedThreshold == 10. && plain.reseedMinSwaps == 20);
    HEPfitPTConfig reseed;
    for (auto line : {"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true",
                      "PTReseedThreshold 2.5 # c*T*sqrt(d)", "PTReseedMinSwaps 7"})
        check(reseed.ParseLine(line));
    reseed.Validate();
    check(reseed.reseed && reseed.reseedThreshold == 2.5 && reseed.reseedMinSwaps == 7);
    reseed.ValidateAdaptation(false, false, 0, 200, 150, 20, true); // legacy prerun is adaptive too
    bool fixed = false;
    try { reseed.ValidateAdaptation(true, true, 5, 200, 150, 20, true); } catch (const std::runtime_error&) { fixed = true; }
    check(fixed);
    reject({"PTReseed true"});
    reject({"PTReseed yes"});
    reject({"PTReseedThreshold 5"});
    reject({"PTReseedMinSwaps 5"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed false", "PTReseedThreshold 5"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedThreshold 0"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedThreshold -1"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedThreshold inf"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedThreshold 3x"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedMinSwaps 0"});
    reject({"ParallelTempering true", "PTTemperatures 1:2", "PTReseed true", "PTReseedMinSwaps 2.5"});
    // Interval jumps: off by default, with or without PT, options require IntervalJump true.
    check(!plain.intervalJump && plain.intervalJumpProbability == 0.1 && plain.intervalJumpMaxBlock == 1
          && !plain.intervalJumpTranslate);
    HEPfitPTConfig jump;
    for (auto line : {"IntervalJumpProbability 0.25 # per sweep", "IntervalJumpMaxBlock 3",
                      "IntervalJumpMap translate", "IntervalJump true"})
        check(jump.ParseLine(line));
    jump.Validate();
    check(jump.intervalJump && !jump.enabled && jump.intervalJumpProbability == 0.25
          && jump.intervalJumpMaxBlock == 3 && jump.intervalJumpTranslate);
    HEPfitPTConfig jumpPT;
    for (auto line : {"ParallelTempering true", "PTTemperatures 1:2", "IntervalJump true",
                      "IntervalJumpProbability 0.9", "IntervalJumpMap mirror"})
        check(jumpPT.ParseLine(line));
    jumpPT.ValidateAdaptation(true, true, 5, 200, 150, 20, true); // any prerun, fixed proposals too
    check(jumpPT.intervalJump && jumpPT.intervalJumpProbability == 0.9 && !jumpPT.intervalJumpTranslate);
    reject({"IntervalJump yes"});
    reject({"IntervalJump"});
    reject({"IntervalJump true false"});
    reject({"IntervalJumpProbability 0.2"});
    reject({"IntervalJump false", "IntervalJumpMaxBlock 2"});
    reject({"IntervalJumpMap mirror"});
    for (auto bad : {"IntervalJumpProbability 0", "IntervalJumpProbability -0.1", "IntervalJumpProbability 1.5",
                     "IntervalJumpProbability 1",
                     "IntervalJumpProbability nan", "IntervalJumpProbability inf", "IntervalJumpProbability 0.1x",
                     "IntervalJumpMaxBlock 0", "IntervalJumpMaxBlock -1", "IntervalJumpMaxBlock 1.5",
                     "IntervalJumpMaxBlock 99999999999", "IntervalJumpMap reflect", "IntervalJumpMap"})
        reject({"IntervalJump true", bad});
    // Gap filling: off by default, PT only, one weight per temperature, w0 = 0, in [0,1],
    // non-decreasing, one positive; the parameter list requires weights.
    check(plain.gapFillWeights.empty() && plain.gapFillParameters.empty());
    HEPfitPTConfig fill;
    for (auto line : {"ParallelTempering true", "PTTemperatures 1:3:10:30",
                      "PTGapFillWeights 0:0.05, 0.3 1 # hot only", "PTGapFillParameters cHu  cqq1_uu # stuck"})
        check(fill.ParseLine(line));
    fill.ValidateAdaptation(true, true, 5, 200, 150, 20, true); // any prerun, fixed proposals too
    check(fill.gapFillWeights == std::vector<double>({0., 0.05, 0.3, 1.})
          && fill.gapFillParameters == std::vector<std::string>({"cHu", "cqq1_uu"}));
    HEPfitPTConfig fillAll;
    for (auto line : {"ParallelTempering true", "PTTemperatures 1:2:4", "PTGapFillWeights 0 0 1"})
        check(fillAll.ParseLine(line));
    fillAll.Validate();
    check(fillAll.gapFillParameters.empty());
    const char* pt3[] = {"ParallelTempering true", "PTTemperatures 1:2:4"};
    for (auto bad : {"PTGapFillWeights 0 1", "PTGapFillWeights 0 0.5 1 1", "PTGapFillWeights 0.1 0.5 1",
                     "PTGapFillWeights 0 -0.1 1", "PTGapFillWeights 0 0.5 1.5", "PTGapFillWeights 0 1 0.5",
                     "PTGapFillWeights 0 0 0", "PTGapFillWeights 0 nan 1", "PTGapFillWeights 0 0.5x 1",
                     "PTGapFillWeights", "PTGapFillParameters"})
        reject({pt3[0], pt3[1], bad});
    reject({pt3[0], pt3[1], "PTGapFillParameters cHu"});
    reject({"PTGapFillWeights 0 1"});
    reject({"ParallelTempering false", "PTGapFillWeights 0 1"});
    // Mode jumps: off by default, with or without PT; the probability requires a library.
    check(plain.modeJumpLibrary.empty() && plain.modeJumpProbability == 0.1);
    HEPfitPTConfig modes;
    for (auto line : {"ModeJumpProbability 0.05 # per sweep", "ModeJumpLibrary modes_PTgap.txt # from build_mode_library.py"})
        check(modes.ParseLine(line));
    modes.Validate();
    check(modes.modeJumpLibrary == "modes_PTgap.txt" && modes.modeJumpProbability == 0.05 && !modes.enabled);
    HEPfitPTConfig modesPT;
    for (auto line : {"ParallelTempering true", "PTTemperatures 1:2", "ModeJumpLibrary m.txt"})
        check(modesPT.ParseLine(line));
    modesPT.ValidateAdaptation(true, true, 5, 200, 150, 20, true); // any prerun, fixed proposals too
    check(modesPT.modeJumpLibrary == "m.txt" && modesPT.modeJumpProbability == 0.1 && !modesPT.modeJumpNearest);
    HEPfitPTConfig nearest;
    for (auto line : {"ModeJumpLibrary m.txt", "ModeJumpRegions nearest"})
        check(nearest.ParseLine(line));
    nearest.Validate();
    check(nearest.modeJumpNearest);
    reject({"ModeJumpRegions nearest"});
    reject({"ModeJumpLibrary m.txt", "ModeJumpRegions closest"});
    reject({"ModeJumpProbability 0.2"});
    reject({"ModeJumpLibrary"});
    reject({"ModeJumpLibrary a.txt b.txt"});
    for (auto bad : {"ModeJumpProbability 0", "ModeJumpProbability 1", "ModeJumpProbability -0.5",
                     "ModeJumpProbability nan", "ModeJumpProbability 0.1x", "ModeJumpProbability"})
        reject({"ModeJumpLibrary m.txt", bad});
    HEPfitPTConfig transforms;
    check(transforms.ParseLine("ProposalTransform logit mstar eps_d # scales"));
    check(transforms.ParseLine("ProposalTransform log gstar"));
    transforms.Validate();
    check(transforms.proposalTransforms.size() == 3 && transforms.proposalTransforms[0].first == "mstar" &&
          transforms.proposalTransforms[0].second && transforms.proposalTransforms[1].first == "eps_d" &&
          transforms.proposalTransforms[2].first == "gstar" && !transforms.proposalTransforms[2].second);
    reject({"ProposalTransform logit"});
    reject({"ProposalTransform sqrt mstar"});
    reject({"ProposalTransform"});
    reject({"ProposalTransform log mstar mstar"});
    reject({"ProposalTransform log mstar", "ProposalTransform logit mstar"});
    std::cout << "PT configuration validation passed\n";
}
