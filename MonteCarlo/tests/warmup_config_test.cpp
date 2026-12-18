#include "WarmupConfig.h"
#include <initializer_list>
#include <iostream>

static void check(bool condition)
{
    if (!condition) throw std::runtime_error("Warmup config assertion failed");
}

static void reject(std::initializer_list<const char*> lines, unsigned budget = 12,
                   unsigned factorized = 3, bool joint = true, bool load = false,
                   bool read = false, bool optimizer = false)
{
    bool failed = false;
    try {
        HEPfitWarmupConfig config;
        for (auto line : lines) config.ParseLine(line);
        config.ValidateRun(budget, factorized, joint, load, read, optimizer);
    } catch (const std::runtime_error&) { failed = true; }
    check(failed);
}

int main()
{
    HEPfitWarmupConfig defaults;
    defaults.Validate();
    check(!defaults.Enabled() && !defaults.staged && !defaults.smooth);
    check(defaults.settlingSweeps == 1000);
    check(!defaults.convergenceWindow && defaults.essPerChain == 100 && defaults.lag == 1);
    HEPfitWarmupConfig rank;
    check(rank.ParseLine("ConvergenceESSPerChain 120"));
    check(rank.ParseLine("MCMCLag 3"));
    check(rank.ParseLine("ConvergenceWindow 90 # sweeps"));
    rank.Validate();
    rank.ValidateConvergence(4, 240, true, 100, false);
    check(rank.essPerChain == 120 && rank.lag == 3 && rank.convergenceWindow == 90);
    auto invalid = [&](unsigned chains, unsigned run, bool fixed, unsigned settling, bool restore) {
        try { rank.ValidateConvergence(chains, run, fixed, settling, restore); }
        catch (const std::runtime_error&) { return true; }
        return false;
    };
    check(invalid(1, 200, true, 90, false) && invalid(2, 200, true, 89, false));
    check(invalid(2, 200, false, 90, false) && invalid(2, 21, true, 90, false));
    check(invalid(2, 200, true, 90, true));
    rank.ParseLine("PreRunPolicy staged");
    rank.ParseLine("SettlingSweeps 100");
    rank.ValidateConvergence(4, 200, false, 0, false);
    auto production = rank;
    for (auto line : {"ConvergenceMaxIterations 500", "ConvergenceCheckInterval 100",
                      "ConvergenceESSPolicy advisory", "ConvergenceScaleTolerance 0.02",
                      "ConvergenceIntervalTolerance 0.15", "ConvergenceTarget SMEFT"})
        check(production.ParseLine(line));
    production.Validate();
    production.ValidateConvergence(10, 200, false, 0, false);
    check(production.advisoryESS && production.checkInterval == 100 && production.maxIterations == 500 &&
          production.ScaleTolerance() == 0.02 && production.intervalTolerance == 0.15);
    auto generic = rank;
    generic.ParseLine("ConvergenceTarget mtop");
    check(generic.ScaleTolerance() == 0.);
    generic.ParseLine("ConvergenceScaleTolerance 0.04");
    check(generic.ScaleTolerance() == 0.04);
    auto smeft = rank;
    smeft.ParseLine("ConvergenceTarget SMEFT");
    check(smeft.ScaleTolerance() == 0.05);
    smeft.ParseLine("ConvergenceScaleTolerance 0");
    check(smeft.ScaleTolerance() == 0.);
    auto disabled = rank;
    disabled.ParseLine("ConvergenceScaleTolerance 0");
    disabled.ParseLine("ConvergenceTarget SMEFT");
    check(disabled.ScaleTolerance() == 0.);
    auto selected = production.ResolveTargets({"A","Cqq1_3333r_LNP","Lambda_NP","CG_LNP","CBs"});
    check(selected.size()==2 && selected.front()=="Cqq1_3333r_LNP" && selected.back()=="CG_LNP");
    bool invalidLimit = false;
    try { production.ValidateConvergence(10, 500, false, 0, false); }
    catch (const std::runtime_error&) { invalidLimit = true; }
    check(invalidLimit);
    reject({"ConvergenceTarget mtop"});
    reject({"ConvergenceWindow 100", "ConvergenceCheckInterval 10", "ConvergenceMaxIterations 20"});
    for (auto line : {"ConvergenceTarget mtop", "ConvergenceCheckInterval 10",
                      "ConvergenceMaxIterations 20", "ConvergenceMaxIterations 2147483648",
                      "ConvergenceESSPolicy ignored", "ConvergenceScaleTolerance -1",
                      "ConvergenceIntervalTolerance 0", "ConvergenceIntervalTolerance nan",
                      "ConvergenceIntervalTolerance 1.1", "ConvergenceScaleTolerance 0.1sd"})
        reject({"ConvergenceWindow 100", "ConvergenceTarget mtop", line});
    reject({"ConvergenceESSPerChain 100"});
    for (auto line : {"ConvergenceWindow 0", "ConvergenceWindow -1", "ConvergenceWindow 4.5",
                      "ConvergenceWindow 2147483648", "MCMCLag 0", "MCMCLag nan",
                      "ConvergenceESSPerChain 0", "MCMCLag 1 2", "ConvergenceMaxDrawsPerChain 0",
                      "ConvergenceMaxDrawsPerChain 1e4", "ConvergenceMaxDrawsPerChain 1000"})
        reject({line});
    // The settling cap must keep at least eight draws and at least the ESS target per chain,
    // whatever the order of the lines.
    check(!defaults.maxDrawsPerChain);
    HEPfitWarmupConfig capped;
    check(capped.ParseLine("ConvergenceMaxDrawsPerChain 240"));
    check(capped.ParseLine("ConvergenceESSPerChain 120"));
    check(capped.ParseLine("ConvergenceWindow 90"));
    capped.Validate();
    check(capped.maxDrawsPerChain == 240);
    reject({"ConvergenceMaxDrawsPerChain 239", "ConvergenceESSPerChain 120", "ConvergenceWindow 90"});
    reject({"ConvergenceWindow 90", "ConvergenceESSPerChain 4", "ConvergenceMaxDrawsPerChain 15"});
    HEPfitWarmupConfig smallest;
    smallest.ParseLine("ConvergenceWindow 90");
    smallest.ParseLine("ConvergenceESSPerChain 4");
    smallest.ParseLine("ConvergenceMaxDrawsPerChain 16");
    smallest.Validate();
    check(!defaults.chainReseed && defaults.chainReseedThreshold == 2. &&
          defaults.chainReseedPatience == 3 && defaults.chainReseedMaxPerChain == 1);
    defaults.ValidateReseed(1, true); // disabled: nothing to check
    check(!defaults.ParseLine("PrerunMaxIter 12"));
    HEPfitWarmupConfig config;
    check(config.ParseLine(" SettlingSweeps 7 # discard"));
    check(config.ParseLine("SmoothAdaptation true\r"));
    check(config.ParseLine("PreRunPolicy staged"));
    config.ValidateRun(12, 3, true, false, false, false);
    check(config.staged && config.smooth && config.settlingSweeps == 7);
    config.ParseLine("SmoothAdaptation false");
    check(config.staged && !config.smooth);
    config.ParseLine("SettlingSweeps 0");
    config.Validate();
    check(config.settlingSweeps == 0);
    HEPfitWarmupConfig independent;
    independent.ParseLine("SmoothAdaptation true");
    independent.ValidateRun(12, 3, true, false, false, false);
    check(!independent.staged && independent.smooth);
    HEPfitWarmupConfig reseed;
    check(reseed.ParseLine("ChainReseedThreshold 3.5 # after the switch is fine"));
    check(reseed.ParseLine("ChainReseedPatience 4"));
    check(reseed.ParseLine("ChainReseedMaxPerChain 2\r"));
    check(reseed.ParseLine("ChainReseed true"));
    check(reseed.ParseLine("PreRunPolicy staged"));
    reseed.ValidateRun(12, 3, true, false, false, false);
    reseed.ValidateReseed(2, false);
    check(reseed.chainReseed && reseed.chainReseedThreshold == 3.5 &&
          reseed.chainReseedPatience == 4 && reseed.chainReseedMaxPerChain == 2);
    bool single = false, fixed = false;
    try { reseed.ValidateReseed(1, false); } catch (const std::runtime_error&) { single = true; }
    try { reseed.ValidateReseed(4, true); } catch (const std::runtime_error&) { fixed = true; }
    check(single && fixed);
    reject({"ChainReseed true"});
    reject({"ChainReseed yes", "PreRunPolicy staged"});
    reject({"ChainReseed", "PreRunPolicy staged"});
    reject({"ChainReseed true", "PreRunPolicy staged", "SettlingSweeps 0"});
    reject({"ChainReseedThreshold 2", "PreRunPolicy staged"});
    reject({"ChainReseed false", "ChainReseedPatience 2", "PreRunPolicy staged"});
    for (auto bad : {"ChainReseedThreshold 0", "ChainReseedThreshold -1", "ChainReseedThreshold nan",
                     "ChainReseedThreshold inf", "ChainReseedThreshold 2x", "ChainReseedPatience 0",
                     "ChainReseedPatience -1", "ChainReseedPatience 1.5", "ChainReseedMaxPerChain 0",
                     "ChainReseedMaxPerChain 2147483648", "ChainReseedPatience 2 3"})
        reject({"ChainReseed true", "PreRunPolicy staged", bad});
    reject({"PreRunPolicy unknown"});
    reject({"PreRunPolicy"});
    reject({"PreRunPolicy staged junk"});
    reject({"SmoothAdaptation yes"});
    reject({"SmoothAdaptation"});
    reject({"SmoothAdaptation true junk"});
    reject({"SettlingSweeps"});
    reject({"SettlingSweeps 2 junk"});
    reject({"SettlingSweeps 1"});
    reject({"PreRunPolicy staged", "SettlingSweeps -1"});
    reject({"PreRunPolicy staged", "SettlingSweeps 1.5"});
    reject({"PreRunPolicy staged", "SettlingSweeps 2x"});
    reject({"PreRunPolicy staged", "SettlingSweeps 2147483648"});
    reject({"PreRunPolicy staged", "SettlingSweeps 999999999999999999999999"});
    reject({"PreRunPolicy staged"}, 0);
    reject({"PreRunPolicy staged", "SettlingSweeps 1"}, 2147483647U);
    reject({"PreRunPolicy staged"}, 12, 12);
    reject({"SmoothAdaptation true"}, 12, 12);
    reject({"PreRunPolicy staged"}, 12, 3, true, true);
    reject({"SmoothAdaptation true"}, 12, 3, true, false, true);
    reject({"PreRunPolicy staged"}, 12, 3, true, false, false, true);
    std::cout << "Warmup defaults, independent controls and configuration validation passed\n";
}
