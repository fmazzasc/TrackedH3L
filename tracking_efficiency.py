#!/usr/bin/env python3
"""Fit cascade mass peaks and compute tracked / all-found efficiency in pT bins."""

import argparse
import math
from array import array
from pathlib import Path

import ROOT
import yaml


from utils import make_chain, fit_mass, read_event_count


def draw_efficiencies(outfile, histograms, events, fraction, png_path):
    ROOT.gStyle.SetOptStat(0)
    canvas = ROOT.TCanvas("cTrackingEff", "", 900, 700)
    canvas.SetLeftMargin(0.13)
    canvas.SetBottomMargin(0.12)
    xi, omega = histograms["xi"], histograms["omega"]
    for hist, color, marker in ((xi, ROOT.kAzure + 2, 20),
                                (omega, ROOT.kRed + 1, 21)):
        hist.SetLineColor(color)
        hist.SetMarkerColor(color)
        hist.SetMarkerStyle(marker)
        hist.SetMarkerSize(1.15)
        hist.SetLineWidth(2)
    xi.SetTitle(";#it{p}_{T} (GeV/#it{c});Tracked / Found")
    xi.GetYaxis().SetRangeUser(0, 1.0)
    xi.GetYaxis().SetTitleOffset(1.4)
    xi.SetStats(0)
    xi.Draw("E1")
    omega.SetStats(0)
    omega.Draw("E1 SAME")
    legend = ROOT.TLegend(0.65, 0.72, 0.87, 0.86)
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.AddEntry(xi, "#Xi", "lep")
    legend.AddEntry(omega, "#Omega", "lep")
    legend.Draw()
    label = ROOT.TLatex()
    label.SetNDC(True)
    label.SetTextSize(0.034)
    label.SetTextFont(42)
    label.DrawLatex(0.17, 0.86, "ALICE Pb-Pb, #sqrt{s_{NN}} = 5.36 TeV")
    label.DrawLatex(0.17, 0.81, f"N_{{events}} (accepted) = {events:,.0f}")
    label.DrawLatex(0.17, 0.76, f"Non-tracked sampling fraction = {fraction:g}")
    canvas.Modified()
    canvas.Update()
    outfile.cd()
    canvas.Write()
    canvas.SaveAs(str(png_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(Path(__file__).resolve().parent / "configs" / "tracking_efficiency.yaml"))
    args = parser.parse_args()
    with open(args.config, encoding="utf-8") as stream:
        cfg = yaml.safe_load(stream)
    base = Path(args.config).resolve().parent
    input_file = (base / cfg["input"]).resolve()
    output_file = (base / cfg["output"]).resolve()
    results_file = (base / cfg["analysis_results"]).resolve()
    events = read_event_count(results_file, cfg["event_counter"])
    edges = array("d", map(float, cfg["pt_edges"]))
    if len(edges) < 2 or any(b <= a for a, b in zip(edges, edges[1:])):
        raise ValueError("pt_edges must be strictly increasing")
    nontracked_fraction = float(cfg["nontracked_sampling_fraction"])
    if not 0 < nontracked_fraction <= 1:
        raise ValueError("nontracked_sampling_fraction must be in (0, 1]")
    ROOT.gROOT.SetBatch(True)
    chains = {kind: make_chain(input_file, name) for kind, name in cfg["trees"].items()}
    if set(chains) != {"tracked", "nontracked"}:
        raise ValueError("trees must have tracked and nontracked entries")
    frames = {kind: ROOT.RDataFrame(chain) for kind, chain in chains.items()}
    output_file.parent.mkdir(parents=True, exist_ok=True)
    outfile = ROOT.TFile(str(output_file), "RECREATE")
    if outfile.IsZombie():
        raise OSError(f"Cannot create {output_file}")
    efficiency_histograms = {}
    for species, spec in cfg["species"].items():
        species_dir = outfile.mkdir(species)
        fit_dir = species_dir.mkdir("fit")
        histograms = {}
        for kind, df in frames.items():
            selected = df
            for cut in cfg.get("common_cuts", []) + spec.get("cuts", []):
                selected = selected.Filter(cut)
            histograms[kind] = selected.Histo2D(
                (f"hMassPt_{species}_{kind}", ";p_{T} (GeV/c);m (GeV/c^{2})",
                 len(edges) - 1, edges, int(spec["mass_bins"]), *map(float, spec["mass_range"])),
                cfg["pt_column"], spec["mass_column"])
        h_eff = ROOT.TH1D("hTrackingEff", ";p_{T} (GeV/c);Tracked / all found", len(edges) - 1, edges)
        h_t = ROOT.TH1D("hSignalTracked", ";p_{T} (GeV/c);Signal yield", len(edges) - 1, edges)
        h_nt = ROOT.TH1D("hSignalNontracked", ";p_{T} (GeV/c);Corrected signal yield", len(edges) - 1, edges)
        h_valid = ROOT.TH1I("hFitValid", ";p_{T} (GeV/c);Both fits valid", len(edges) - 1, edges)
        for index in range(1, len(edges)):
            yields = {}
            for kind, handle in histograms.items():
                projection = handle.GetValue().ProjectionY(
                    f"hMass_{species}_{kind}_pt{index}", index, index)
                yields[kind] = fit_mass(projection, spec, f"{species}_{kind}_pt{index}", fit_dir)
            for kind, summary in (("tracked", h_t), ("nontracked", h_nt)):
                if yields[kind] is not None:
                    scale = 1 / nontracked_fraction if kind == "nontracked" else 1
                    summary.SetBinContent(index, yields[kind][0] * scale)
                    summary.SetBinError(index, yields[kind][1] * scale)
            if any(value is None for value in yields.values()):
                continue
            tracked, et = yields["tracked"]
            nontracked, en = yields["nontracked"]
            nontracked /= nontracked_fraction
            en /= nontracked_fraction
            total = tracked + nontracked
            if total <= 0:
                continue
            h_valid.SetBinContent(index, 1)
            h_eff.SetBinContent(index, tracked / total)
            # Propagate errors from independent fits of disjoint samples.
            h_eff.SetBinError(index, math.hypot(nontracked * et, tracked * en) / total**2)
        species_dir.cd()
        h_eff.Write()
        efficiency_histograms[species] = h_eff
        h_t.Write()
        h_nt.Write()
        h_valid.Write()
        fit_dir.cd()
        for handle in histograms.values():
            handle.GetValue().Write()
    draw_efficiencies(outfile, efficiency_histograms, events, nontracked_fraction,
                      output_file.with_suffix(".png"))
    outfile.Close()
    print(f"Wrote {output_file}", flush=True)


if __name__ == "__main__":
    main()
