#include <iostream>
#include <map>
#include <algorithm>
#include <vector>
#include <cmath>

#include <TString.h>
#include <ROOT/RDataFrame.hxx>
#include <TChain.h>
#include <TVector3.h>
#include <TLorentzVector.h>
#include <TLegend.h>

#include <TCanvas.h>
#include <TLine.h>
#include <TGraph.h>
#include <TGaxis.h>
#include <TMarker.h>

#include "../inc/KLOETools.h"
#include <const.h>
#include <ErrorLogs.h>
#include <TFile.h>
#include <TObject.h>
#include <TH1D.h>

double calculate_angle_between_tracks(const ROOT::RVec<double> &Kchrec, const ROOT::RVec<double> &ip, const ROOT::RVec<double> &trk1, const ROOT::RVec<double> &trk2)
{
  if (Kchrec.size() < 9)
  {
    std::cerr << "[-] Error: Kchrec vector does not have enough elements." << std::endl;
    return -1;
  }

  if (ip.size() < 3)
  {
    std::cerr << "[-] Error: ip vector does not have enough elements." << std::endl;
    return -1;
  }

  if (trk1.size() < 4 || trk2.size() < 4)
  {
    std::cerr << "[-] Error: Track vectors do not have enough elements." << std::endl;
    return -1;
  }

  TVector3 KchrecGeometrical(Kchrec[6] - ip[0],
                             Kchrec[7] - ip[1],
                             Kchrec[8] - ip[2]);

  Double_t KchrecMom = sqrt(std::pow(Kchrec[3], 2) - std::pow(PhysicsConstants::mK0, 2));
  Double_t Norm = KchrecGeometrical.Mag();
  KchrecGeometrical = KchrecGeometrical * (KchrecMom / Norm);

  TVector3 boost(-KchrecGeometrical.X() / Kchrec[3],
                 -KchrecGeometrical.Y() / Kchrec[3],
                 -KchrecGeometrical.Z() / Kchrec[3]);

  TLorentzVector track_mom1(trk1[0], trk1[1], trk1[2], trk1[3]);
  TLorentzVector track_mom2(trk2[0], trk2[1], trk2[2], trk2[3]);

  track_mom1.Boost(boost);
  track_mom2.Boost(boost);

  double angle = track_mom1.Vect().Angle(track_mom2.Vect()) * (180.0 / M_PI);

  if (std::isnan(angle))
  {
    return -1;
  }
  return angle;
}

auto find_maximum_histogram(const std::map<TString, double> &histograms_max)
{
  return std::max_element(histograms_max.begin(), histograms_max.end(),
                          [](const std::pair<TString, double> &a, const std::pair<TString, double> &b)
                          {
                            return a.second < b.second;
                          });
}

enum class OptimizationCriterion {
  Purity,       // S / (S + B)
  Significance  // S / sqrt(S + B)
};

struct CutResult
{
  double min_cut;
  double max_cut;
  double best_score; // Zastąpiło best_purity – przechowuje max (Purity lub Significance)
  double purity;     // Czystość w punkcie optymalnym
  double significance; // Znaczenie statystyczne w punkcie optymalnym
  double signal_yield;
  double background_yield;
  double efficiency;
};

CutResult optimize_asymmetric_cuts(
    TH1D *h_signal,
    double total_signal_before_cuts,
    const std::vector<TH1D *> &bkgs,
    double peak_val,
    double scan_range,
    int step_bins = 1,
    bool symmetric = false,
    TString var_name = "var",
    OptimizationCriterion criterion = OptimizationCriterion::Purity)
{
  CutResult best_res{0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0};

  if (total_signal_before_cuts <= 0) {
    std::cerr << "[-] Error: Total signal before cuts is <= 0." << std::endl;
    return best_res;
  }

  int peak_bin = h_signal->GetXaxis()->FindBin(peak_val);
  int scan_bins = scan_range / h_signal->GetXaxis()->GetBinWidth(1);

  int min_bin_limit = std::max(1, peak_bin - scan_bins);
  int max_bin_limit = std::min(h_signal->GetNbinsX(), peak_bin + scan_bins);

  double x_min_val = h_signal->GetXaxis()->GetBinLowEdge(min_bin_limit);
  double x_max_val = h_signal->GetXaxis()->GetBinUpEdge(peak_bin);
  double y_min_val = h_signal->GetXaxis()->GetBinLowEdge(peak_bin);
  double y_max_val = h_signal->GetXaxis()->GetBinUpEdge(max_bin_limit);

  int n_bins_x = (peak_bin - min_bin_limit) / step_bins + 1;
  int n_bins_y = (max_bin_limit - peak_bin) / step_bins + 1;

  TString metric_name = (criterion == OptimizationCriterion::Purity) ? "Purity" : "Significance";

  // Deklaracja histogramów 2D
  TH2D h2_eff(
      "h2_eff_" + var_name,
      "Signal Efficiency;Lower Cut Range;Upper Cut Range;Efficiency",
      n_bins_x, x_min_val, x_max_val,
      n_bins_y, y_min_val, y_max_val);

  TH2D h2_metric(
      "h2_metric_" + var_name,
      metric_name + ";" + var_name + " Lower Cut;" + var_name + " Upper Cut;" + metric_name,
      n_bins_x, x_min_val, x_max_val,
      n_bins_y, y_min_val, y_max_val);

  // Skanowanie przestrzeni parametrów
  for (int left_bin = min_bin_limit; left_bin <= peak_bin; left_bin += step_bins)
  {
    for (int right_bin = peak_bin; right_bin <= max_bin_limit; right_bin += step_bins)
    {
      if (symmetric && (peak_bin - left_bin != right_bin - peak_bin))
      {
        continue;
      }

      double S = h_signal->Integral(left_bin, right_bin);
      double B = 0.0;
      for (auto *h_bkg : bkgs)
      {
        B += h_bkg->Integral(left_bin, right_bin);
      }

      if (S + B <= 0)
        continue;

      double purity = S / (S + B);
      double significance = S / std::sqrt(S + B);
      double efficiency = S / total_signal_before_cuts;

      double current_score = (criterion == OptimizationCriterion::Purity) ? purity : significance;

      double cut_min = h_signal->GetXaxis()->GetBinLowEdge(left_bin);
      double cut_max = h_signal->GetXaxis()->GetBinUpEdge(right_bin);

      // Wypełnianie TH2D
      h2_eff.Fill(cut_min, cut_max, efficiency);
      h2_metric.Fill(cut_min, cut_max, current_score);

      // Zapamiętywanie najlepszego wyniku
      if (current_score > best_res.best_score)
      {
        best_res.best_score = current_score;
        best_res.purity = purity;
        best_res.significance = significance;
        best_res.min_cut = cut_min;
        best_res.max_cut = cut_max;
        best_res.signal_yield = S;
        best_res.background_yield = B;
        best_res.efficiency = efficiency;
      }
    }
  }

  // --- RYSOWANIE TH2D ---
  gStyle->SetPalette(kBird); // Wyrazista paleta kolorów

  // 1. Wykres Efficiency
  TCanvas c_eff("c_eff_2d_" + var_name, "Efficiency 2D Map", 900, 800);
  c_eff.SetRightMargin(0.15);
  c_eff.SetLeftMargin(0.12);

  h2_eff.SetStats(0);
  h2_eff.Draw("COLZ");

  TMarker marker_opt(best_res.min_cut, best_res.max_cut, 29); // Gwiazdka dla punktu optymalnego
  marker_opt.SetMarkerSize(2.5);
  marker_opt.SetMarkerColor(kRed);
  marker_opt.Draw();

  c_eff.Write("c_eff_2d_" + var_name);

  // 2. Wykres Wybranej Metryki (Purity / Significance)
  TCanvas c_metric("c_metric_2d_" + var_name, metric_name + " 2D Map", 900, 800);
  c_metric.SetRightMargin(0.15);
  c_metric.SetLeftMargin(0.12);

  h2_metric.SetStats(0);
  h2_metric.Draw("COLZ");
  marker_opt.Draw();

  c_metric.Write("c_metric_2d_" + var_name);

  return best_res;
}

int optimize_cuts(TString file_path)
{
  KLOE::setGlobalStyle();

  ErrorHandling::ErrorLogs logger("logs/");
  Utils::InitializeVariables(logger);

  TChain chain("h1");
  chain.Add(file_path + "/*.root");

  ROOT::RDataFrame df(chain);

  // 1. Drzewo BEZ CIĘĆ WSTĘPNYCH - służy do zliczenia całkowitej ilości sygnału
  auto df_unfiltered = df.Define("minv2trk", "Kchrec[5]")
                         .Define("track_angle",
                                 &calculate_angle_between_tracks,
                                 {"Kchboost", "ip", "trk1", "trk2"});

  // 2. Drzewo Z CIĘCIAMI WSTĘPNYMI
  TString filter_cond = "true";//Qmiss >= 99. && Qmiss <= 117 && track_angle >= 113.4 && track_angle <= 176.4";
  auto df_defined = df_unfiltered.Filter(filter_cond.Data());

  TFile outfile("histos.root", "RECREATE");
  if (outfile.IsZombie())
  {
    std::cerr << "[-] Error: Could not create output file histos.root" << std::endl;
    return -1;
  }

  std::map<TString, std::map<TString, ROOT::RDF::RResultPtr<TH1D>>> histograms;
  std::map<TString, std::map<TString, ROOT::RDF::RResultPtr<TH1D>>> histograms_unfiltered;

  std::vector<std::string> vars = {"track_angle", "Qmiss", "minv2trk"};
  std::map<TString, TString> histograms_titles = {
      {"track_angle", "Angle between tracks in Kaon CM;#theta_{CM} [#circ];Events"},
      {"Qmiss", "Missing energy;Q_{miss} [MeV];Events"},
      {"minv2trk", "Invariant mass of two tracks;m^{inv}_{+-} [MeV/c^{2}];Events"}};
  std::map<TString, int> histograms_bins = {{"track_angle", 1000.0}, {"Qmiss", 1000.0}, {"minv2trk", 1000.0}};
  std::map<TString, double> histograms_min_range = {{"track_angle", 0.0}, {"Qmiss", 0.0}, {"minv2trk", 0.0}};
  std::map<TString, double> histograms_max_range = {{"track_angle", 180.0}, {"Qmiss", 300.0}, {"minv2trk", 1000.0}};

  // FAZA 1: Rejestracja żądań histogramów w RDF
  for (const auto &var : vars)
  {
    for (const auto &pair : KLOE::channName)
    {
      TString channName = pair.second;
      if (channName == "Data" || channName == "MC sum")
        continue;

      TString hist_unique_name = "h_" + var + "_" + (std::string)channName;
      TString hist_unfiltered_name = "h_raw_" + var + "_" + (std::string)channName;

      ROOT::RDF::TH1DModel model(
          hist_unique_name,
          histograms_titles[var],
          histograms_bins[var],
          histograms_min_range[var],
          histograms_max_range[var]);

      // Histogram z cięciem przefiltrowanym
      histograms[var][channName] = df_defined.Filter("mctruth == " + std::to_string(pair.first)).Histo1D(model, var);

      // Histogram czysty (tylko po mctruth, BEZ filtrowania po Qmiss)
      model.fName = hist_unfiltered_name;
      histograms_unfiltered[var][channName] = df_unfiltered.Filter("mctruth == " + std::to_string(pair.first)).Histo1D(model, var);
    }
  }

  // FAZA 2: Rysowanie podstawowych wykresów
  for (const auto &var : vars)
  {
    std::map<TString, double> histograms_max;

    for (auto &pair : histograms[var])
    {
      histograms_max[pair.first] = pair.second->GetMaximum();
    }

    auto max_it = find_maximum_histogram(histograms_max);
    TString max_channel = max_it->first;

    TCanvas *c = new TCanvas(("c_" + var).c_str(), var.c_str(), 1200, 1200);
    TLegend *legend = new TLegend(0.7, 0.7, 0.9, 0.9);

    histograms[var][max_channel]->GetYaxis()->SetRangeUser(0, histograms_max[max_channel] * 1.2);
    histograms[var][max_channel]->SetLineColor(KLOE::channColor.at(max_channel));
    histograms[var][max_channel]->DrawCopy("HIST");

    legend->AddEntry(histograms[var][max_channel].GetPtr(), KLOE::channTitle.at(max_channel), "l");

    for (auto &pair : histograms[var])
    {
      if (pair.first == max_channel)
        continue;

      pair.second->SetLineColor(KLOE::channColor.at(pair.first));
      pair.second->DrawCopy("HIST SAME");

      legend->AddEntry(pair.second.GetPtr(), KLOE::channTitle.at(pair.first), "l");
    }
    legend->Draw();

    c->Write(var.c_str());
    delete c;
  }

  // -------------------------------------------------------------------------
  // 3. FAZA 3: OPTYMALIZACJA CIĘĆ DLA ZMIENNEJ "track_angle"
  // -------------------------------------------------------------------------
  TString var_to_opt = "Qmiss"; // Zmienna, dla której chcemy zoptymalizować cięcia
  TString signal_channel = "Semileptonic";

  TH1D *h_sig = histograms[var_to_opt][signal_channel].GetPtr();
  
  // Pobieramy CAŁKOWITĄ ilość sygnału PRZED jakimikolwiek cięciami selekcji
  double total_signal_before_cuts = histograms_unfiltered[var_to_opt][signal_channel]->Integral(1, histograms_unfiltered[var_to_opt][signal_channel]->GetNbinsX());

  std::vector<TH1D *> h_bkgs;
  for (auto &pair : histograms[var_to_opt])
  {
    const TString &ch_name = pair.first;
    auto &h_ptr = pair.second;

    if (ch_name != signal_channel && ch_name != "Data")
    {
      h_bkgs.push_back(h_ptr.GetPtr());
    }
  }

  // Wybierz kryterium: OptimizationCriterion::Purity LUB OptimizationCriterion::Significance
  OptimizationCriterion opt_mode = OptimizationCriterion::Significance;

  CutResult opt = optimize_asymmetric_cuts(
      h_sig, 
      total_signal_before_cuts, 
      h_bkgs, 
      h_sig->GetBinCenter(h_sig->GetMaximumBin()), 
      20 * h_sig->GetRMS(), 
      1, 
      false, 
      var_to_opt,
      opt_mode // <--- Przekazanie kryterium
  );

  std::cout << "==========================================" << std::endl;
  std::cout << "[+] OPTYMALNE CIĘCIE DLA: " << var_to_opt << std::endl;
  std::cout << "  - Kryterium: " << (opt_mode == OptimizationCriterion::Purity ? "PURITY" : "SIGNIFICANCE") << std::endl;
  std::cout << "  - Zakres: [" << opt.min_cut << " , " << opt.max_cut << "]" << std::endl;
  std::cout << "  - Absolute Efficiency: " << opt.efficiency * 100.0 << " %" << std::endl;
  std::cout << "  - Purity (S / (S + B)): " << opt.purity * 100.0 << " %" << std::endl;
  std::cout << "  - Significance (S / sqrt(S + B)): " << opt.significance << std::endl;
  std::cout << "  - Sygnał: " << opt.signal_yield << " | Tło: " << opt.background_yield << std::endl;
  std::cout << "==========================================" << std::endl;

  outfile.Close();
  return 0;
}