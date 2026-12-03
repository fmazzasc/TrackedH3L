"""Shared tree-reading and RooFit methods for H3L, Omega and Xi.

Species-specific selections and efficiency definitions stay in the analysis scripts.
"""

import math

import ROOT


def make_chain(filename, tree_name):
    """Use the DF_* directory/TChain convention of non-prompt-analysis."""
    source = ROOT.TFile.Open(str(filename))
    if not source or source.IsZombie():
        raise OSError(f"Cannot open {filename}")
    chain = ROOT.TChain(tree_name)
    count = 0
    for key in source.GetListOfKeys():
        if key.GetName().startswith("DF_"):
            directory = source.Get(key.GetName())
            if directory and directory.Get(tree_name):
                chain.Add(f"{filename}/{key.GetName()}/{tree_name}")
                count += 1
    source.Close()
    if count == 0:
        raise ValueError(f"No DF_*/{tree_name} in {filename}")
    print(f"{tree_name}: {count} trees, {chain.GetEntries()} candidates", flush=True)
    return chain


def fit_mass(hist, cfg, tag, directory):
    """Extended binned RooFit Crystal Ball plus configurable background fit."""
    directory.cd()
    hist.Write()
    entries = hist.Integral()
    if entries < cfg.get("min_entries", 10):
        print(f"{tag}: {entries:.0f} entries; skipped", flush=True)
        return None
    low, high = map(float, cfg["mass_range"])
    peak = float(cfg["mass"])
    mean_half_width = float(cfg.get("mean_half_width", 0.008))
    initial, sigma_low, sigma_high = map(float, cfg["sigma"])
    mass = ROOT.RooRealVar(f"mass_{tag}", "m (GeV/c^{2})", low, high)
    data = ROOT.RooDataHist(f"data_{tag}", "data", ROOT.RooArgList(mass), hist)
    mean = ROOT.RooRealVar(f"mean_{tag}", "mean", peak, peak - mean_half_width,
                           peak + mean_half_width)
    sigma = ROOT.RooRealVar(f"sigma_{tag}", "sigma", initial, sigma_low, sigma_high)
    alpha_l = ROOT.RooRealVar(f"alphaL_{tag}", "alphaL", 1.5, 0.1, 10)
    n_l = ROOT.RooRealVar(f"nL_{tag}", "nL", 3.0, 1.01, 30)
    alpha_r = ROOT.RooRealVar(f"alphaR_{tag}", "alphaR", 1.5, 0.1, 10)
    n_r = ROOT.RooRealVar(f"nR_{tag}", "nR", 3.0, 1.01, 30)
    for parameter in (alpha_l, n_l, alpha_r, n_r):
        parameter.setConstant(True)
    signal = ROOT.RooCrystalBall(f"signal_{tag}", "signal", mass, mean, sigma,
                                 alpha_l, n_l, alpha_r, n_r)
    background_kind = cfg.get("background", "exponential")
    if background_kind == "none":
        background = None
    elif background_kind == "pol2":
        # A degree-two Bernstein polynomial stays nonnegative over the fit range.
        coefficient0 = ROOT.RooRealVar(f"bkg0_{tag}", "background coefficient 0", 1.)
        coefficient0.setConstant(True)
        coefficient1 = ROOT.RooRealVar(f"bkg1_{tag}", "background coefficient 1", 1., 0., 20.)
        coefficient2 = ROOT.RooRealVar(f"bkg2_{tag}", "background coefficient 2", 1., 0., 20.)
        background = ROOT.RooBernstein(f"background_{tag}", "background", mass,
                                       ROOT.RooArgList(coefficient0, coefficient1, coefficient2))
    elif background_kind == "exponential":
        slope = ROOT.RooRealVar(f"slope_{tag}", "background slope", -2, -100, 100)
        background = ROOT.RooExponential(f"background_{tag}", "background", mass, slope)
    else:
        raise ValueError(f"Unknown background model: {background_kind}")
    nsig = ROOT.RooRealVar(f"nsig_{tag}", "signal yield", entries * 0.5, 0, entries * 2)
    if background is None:
        model = ROOT.RooExtendPdf(f"model_{tag}", "model", signal, nsig)
    else:
        nbkg = ROOT.RooRealVar(f"nbkg_{tag}", "background yield", entries * 0.5, 0, entries * 2)
        model = ROOT.RooAddPdf(f"model_{tag}", "model", ROOT.RooArgList(signal, background),
                               ROOT.RooArgList(nsig, nbkg))
    result = model.fitTo(data, ROOT.RooFit.Save(True), ROOT.RooFit.Extended(True),
                         ROOT.RooFit.PrintLevel(-1))
    # MINUIT can return status 0 with a large EDM (not converged); refit then too.
    if result.status() != 0 or result.covQual() < 2 or result.edm() > 1e-3:
        result = model.fitTo(data, ROOT.RooFit.Save(True), ROOT.RooFit.Extended(True),
                             ROOT.RooFit.Strategy(2), ROOT.RooFit.Hesse(True),
                             ROOT.RooFit.PrintLevel(-1))
    frame = mass.frame(ROOT.RooFit.Title(tag))
    data.plotOn(frame, ROOT.RooFit.Name("data"))
    model.plotOn(frame, ROOT.RooFit.Name("model"))
    if background is not None:
        model.plotOn(frame, ROOT.RooFit.Components(background.GetName()),
                     ROOT.RooFit.LineStyle(ROOT.kDashed), ROOT.RooFit.LineColor(ROOT.kRed))
    if cfg.get("fit_annotations", False):
        signal_count = max(0., nsig.getVal())
        background_count = max(0., nbkg.getVal()) if background is not None else 0.
        total_count = signal_count + background_count
        box = ROOT.TPaveText(0.54, 0.67, 0.89, 0.89, "NDC")
        box.SetBorderSize(0)
        box.SetFillStyle(0)
        box.SetTextAlign(12)
        box.SetTextSize(0.035)
        box.AddText(f"S = {signal_count:.1f} #pm {nsig.getError():.1f}")
        box.AddText(f"B = {background_count:.1f}" if background is None
                    else f"B = {background_count:.1f} #pm {nbkg.getError():.1f}")
        box.AddText(f"S/B = {signal_count / background_count:.2f}"
                    if background_count > 0 else "S/B = n/a")
        box.AddText(f"S/#sqrt{{S+B}} = {signal_count / math.sqrt(total_count):.2f}"
                    if total_count > 0 else "S/#sqrt{S+B} = n/a")
        frame.addObject(box)
    directory.cd()
    frame.Write(f"frame_{tag}")
    result.Write(f"result_{tag}")
    if result.status() != 0 or result.covQual() < 2 or not math.isfinite(nsig.getError()):
        print(f"{tag}: invalid fit, status={result.status()}, covariance={result.covQual()}", flush=True)
        return None
    print(f"{tag}: {nsig.getVal():.1f} +/- {nsig.getError():.1f}", flush=True)
    return nsig.getVal(), nsig.getError()


def read_event_count(filename, object_path):
    source = ROOT.TFile.Open(str(filename))
    if not source or source.IsZombie():
        raise OSError(f"Cannot open {filename}")
    counter = source.Get(object_path)
    if not counter or not counter.InheritsFrom("TH1"):
        source.Close()
        raise ValueError(f"Missing event counter {object_path} in {filename}")
    count = counter.Integral()
    source.Close()
    return count


