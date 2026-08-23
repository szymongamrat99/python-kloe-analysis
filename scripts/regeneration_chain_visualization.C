// =============================================================================
// regeneration_chain_visualization.C
//
// Łańcuszek wizualizacji korekcji regeneracji krok po kroku:
//
//  Step 1  — data vs MC (Signal + tła) bez Regeneracji i z Regeneracją
//  Step 2  — data − MC_bez_Regen  (wyizolowana Regeneracja z danych)
//  Step 3  — data − MC_z_Regen    (residua po odjęciu surowej Regeneracji)
//  Step 4  — data − MC_Regen_corr (residua po korekcji wagami 2D)
//  Step 5  — 1D histogram reszt (Step 4) z dopasowaniem Gaussa
//  Step 6  — Macierze 2D wag z zaznaczonymi zakresami stosowania korekcji
//            (spherical: R, cylindrical: rho) dla charged i neutral
//
// Zakresy korekcji są hard-coded tutaj (nie w conficu) zgodnie z zasadą
// stosowaną w cp_fit_final.cpp i correction_application.C.
// =============================================================================

#include <TH1F.h>
#include <TH2F.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TChain.h>
#include <TROOT.h>
#include <TString.h>
#include <TMath.h>
#include <TLegend.h>
#include <TLine.h>
#include <TBox.h>
#include <TLatex.h>
#include <TF1.h>
#include <TPad.h>

#include <string>
#include <limits>
#include <unordered_map>
#include <vector>

#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <TVector3.h>

#include "const.h"
#include "ErrorLogs.h"
#include "interference.h"
#include "inc/KLOETools.h"

// =============================================================================
// Pomocnicza: rysuje hist Data (PE) vs MC sum (HIST) z legendą i zapisuje
// =============================================================================
static void DrawDataMC(TH1 *hData, std::vector<TH1 *> hMCs, std::vector<TString> labels,
                       TString yTitle, TString outFile, double scaleFactor = 1.0)
{
  TCanvas *c = new TCanvas("_c_dmc", "", 900, 700);
  c->SetLeftMargin(0.13);

  double ymax = hData->GetMaximum() * 1.5;
  hData->GetYaxis()->SetRangeUser(0, ymax);
  hData->GetYaxis()->SetTitle(yTitle);
  hData->SetMarkerStyle(20);
  hData->SetMarkerSize(0.8);
  hData->SetLineColor(kBlack);
  hData->Draw("PE");

  TLegend *leg = new TLegend(0.55, 0.55, 0.90, 0.88);
  leg->SetBorderSize(0);
  leg->AddEntry(hData, "data", "pe");
  for (size_t i = 0; i < hMCs.size(); ++i)
  {
    hMCs[i]->Scale(scaleFactor);
    hMCs[i]->Draw("HIST SAME");
    leg->AddEntry(hMCs[i], labels[i], "l");
  }
  leg->Draw();
  c->Print(outFile);
  delete leg;
  delete c;
}

// =============================================================================
// Pomocnicza: panel Data/MC z residuami (górny panel ratio)
// =============================================================================
static void DrawWithRatio(TH1 *hData, TH1 *hMC, TString mcLabel,
                          TString yTitle, TString outFile)
{
  TCanvas *c = new TCanvas("_c_ratio", "", 900, 900);
  TPad *pUp   = new TPad("pU","", 0, 0.30, 1, 1.00); pUp->SetBottomMargin(0.02); pUp->Draw();
  TPad *pDown = new TPad("pD","", 0, 0.00, 1, 0.30); pDown->SetTopMargin(0.02); pDown->SetBottomMargin(0.35); pDown->Draw();

  pUp->cd();
  double ymax = std::max(hData->GetMaximum(), hMC->GetMaximum()) * 1.4;
  hData->GetYaxis()->SetRangeUser(0, ymax);
  hData->GetYaxis()->SetTitle(yTitle);
  hData->GetXaxis()->SetLabelSize(0);
  hData->SetMarkerStyle(20); hData->SetMarkerSize(0.8); hData->SetLineColor(kBlack);
  hData->Draw("PE");
  hMC->SetLineColor(kRed+1); hMC->SetLineWidth(2);
  hMC->Draw("HIST SAME");

  TLegend *leg = new TLegend(0.55, 0.65, 0.90, 0.88);
  leg->SetBorderSize(0);
  leg->AddEntry(hData, "data", "pe");
  leg->AddEntry(hMC, mcLabel, "l");
  leg->Draw();

  // Residua: (Data - MC) / sqrt(MC)
  pDown->cd();
  TH1D *hRes = (TH1D *)hData->Clone("_hRes");
  hRes->Add(hMC, -1.0);
  int nbins = hRes->GetNbinsX();
  for (int i = 1; i <= nbins; ++i)
  {
    double mc = hMC->GetBinContent(i);
    double d  = hData->GetBinContent(i);
    double err = (mc > 0) ? std::sqrt(hData->GetBinError(i)*hData->GetBinError(i) + hMC->GetBinError(i)*hMC->GetBinError(i)) : 0;
    double pull = (err > 0) ? (d - mc) / err : 0;
    hRes->SetBinContent(i, pull);
    hRes->SetBinError(i, (err > 0) ? 1.0 : 0.0);
  }
  hRes->SetTitle("");
  hRes->GetYaxis()->SetTitle("(data-MC)/#sigma");
  hRes->GetYaxis()->SetTitleSize(0.10);
  hRes->GetYaxis()->SetTitleOffset(0.45);
  hRes->GetXaxis()->SetTitleSize(0.12);
  hRes->GetYaxis()->SetLabelSize(0.08);
  hRes->GetXaxis()->SetLabelSize(0.10);
  hRes->GetYaxis()->SetRangeUser(-4, 4);
  hRes->SetMarkerStyle(20); hRes->SetMarkerSize(0.6);
  hRes->SetLineColor(kBlack);
  hRes->Draw("PE");

  // Linia zerowa
  double xmin = hRes->GetXaxis()->GetXmin(), xmax = hRes->GetXaxis()->GetXmax();
  TLine *l0 = new TLine(xmin, 0, xmax, 0);
  l0->SetLineColor(kRed); l0->SetLineStyle(2); l0->SetLineWidth(2); l0->Draw();
  TLine *lp2 = new TLine(xmin, 2, xmax, 2);
  lp2->SetLineColor(kGray+1); lp2->SetLineStyle(3); lp2->Draw();
  TLine *lm2 = new TLine(xmin, -2, xmax, -2);
  lm2->SetLineColor(kGray+1); lm2->SetLineStyle(3); lm2->Draw();

  c->Print(outFile);
  delete hRes;
  delete leg;
  delete c; // canvas owns pUp/pDown — nie usuwamy ich osobno
}

// =============================================================================
// Pomocnicza: 2D macierz wag z narysowanymi prostokątami zakresów korekcji
// =============================================================================
static void DrawMatrixWithRanges(TH2 *hMatrix, TString varType, TString label,
                                  double rangeMin1, double rangeMax1,
                                  double rangeMin2, double rangeMax2,
                                  TString outFile)
{
  // varType: "R" (spherical) lub "rho" (cylindrical)
  // Dwa zakresy: BeamPipe i (opcjonalnie) DC — rangeMin2<0 oznacza brak drugiego
  TCanvas *c = new TCanvas("_c_mat", "", 950, 750);
  c->SetRightMargin(0.15);
  c->SetLeftMargin(0.12);

  hMatrix->SetStats(kFALSE);
  hMatrix->Draw("COLZ");

  double tmin = hMatrix->GetXaxis()->GetXmin();
  double tmax = hMatrix->GetXaxis()->GetXmax();

  // Zakres 1
  {
    TBox *b = new TBox(tmin, rangeMin1, tmax, rangeMax1);
    b->SetFillColorAlpha(kRed, 0.18);
    b->SetLineColor(kRed); b->SetLineWidth(2);
    b->Draw("L SAME");
    TLine *l1 = new TLine(tmin, rangeMin1, tmax, rangeMin1);
    l1->SetLineColor(kRed); l1->SetLineWidth(2); l1->SetLineStyle(2); l1->Draw();
    TLine *l2 = new TLine(tmin, rangeMax1, tmax, rangeMax1);
    l2->SetLineColor(kRed); l2->SetLineWidth(2); l2->SetLineStyle(2); l2->Draw();
  }
  // Zakres 2 (jeśli istnieje)
  if (rangeMin2 >= 0)
  {
    TBox *b = new TBox(tmin, rangeMin2, tmax, rangeMax2);
    b->SetFillColorAlpha(kBlue, 0.18);
    b->SetLineColor(kBlue); b->SetLineWidth(2);
    b->Draw("L SAME");
    TLine *l1 = new TLine(tmin, rangeMin2, tmax, rangeMin2);
    l1->SetLineColor(kBlue); l1->SetLineWidth(2); l1->SetLineStyle(2); l1->Draw();
    TLine *l2 = new TLine(tmin, rangeMax2, tmax, rangeMax2);
    l2->SetLineColor(kBlue); l2->SetLineWidth(2); l2->SetLineStyle(2); l2->Draw();
  }

  TLegend *leg = new TLegend(0.12, 0.78, 0.55, 0.92);
  leg->SetBorderSize(0);
  leg->SetFillColorAlpha(kWhite, 0.7);
  // Użyj TH1F jako proxy do legendy (TBox na stosie powoduje UB z AddEntry)
  TH1F *dBP = new TH1F("_dBP","",1,0,1); dBP->SetFillColorAlpha(kRed,0.4); dBP->SetLineColor(kRed);
  leg->AddEntry(dBP, "Zakres BP (beam pipe)", "f");
  TH1F *dDC = nullptr;
  if (rangeMin2 >= 0) {
    dDC = new TH1F("_dDC","",1,0,1); dDC->SetFillColorAlpha(kBlue,0.4); dDC->SetLineColor(kBlue);
    leg->AddEntry(dDC, "Zakres DC (drift chamber)", "f");
  }
  leg->Draw();

  TLatex tx; tx.SetNDC(); tx.SetTextSize(0.033);
  tx.DrawLatex(0.15, 0.95, label);

  c->Print(outFile);
  delete dBP; delete dDC; delete leg; delete c;
}

// =============================================================================
// Główna funkcja
// =============================================================================
void regeneration_chain_visualization(TString root_file_date)
{
  gROOT->SetBatch(kTRUE);
  gErrorIgnoreLevel = kSysError;
  KLOE::setGlobalStyle();
  gStyle->SetOptStat(0);

  ErrorHandling::ErrorLogs logger("logs/");
  Utils::InitializeVariables(logger);
  KLOE::interference interf;

  TChain *chain = new TChain("h1");
  KloeTools::LoadSignalChains(chain, root_file_date);

  // ─── TTreeReader ─────────────────────────────────────────────────────────────
  TTreeReader reader(chain);
  TTreeReaderValue<Double_t> time_ch_fit(reader, "KaonChTimeCMSignalFit");
  TTreeReaderValue<Double_t> time_ne_fit(reader, "KaonNeTimeCMSignalFit");
  TTreeReaderValue<Double_t> time_ch_mc (reader, "KaonChTimeCMMC");
  TTreeReaderValue<Double_t> time_ne_mc (reader, "KaonNeTimeCMMC");
  TTreeReaderValue<Double_t> Bx(reader, "Bx"), By(reader, "By"), Bz(reader, "Bz");
  TTreeReaderValue<Double_t> minv4gam(reader, "minv4gam");
  TTreeReaderArray<Double_t> Knerec(reader, "Knerec");
  TTreeReaderArray<Double_t> KnerecSix(reader, "KnerecSix");
  TTreeReaderArray<Double_t> Kchrec(reader, "Kchrec");
  TTreeReaderArray<Double_t> KnerecFit(reader, "KnerecFit");
  TTreeReaderArray<Double_t> KchrecFit(reader, "KchrecFit");
  TTreeReaderArray<Double_t> KchrecClosest(reader, "KchrecClosest");
  TTreeReaderArray<Double_t> trk1Fit(reader, "trk1Fit");
  TTreeReaderArray<Double_t> trk2Fit(reader, "trk2Fit");
  TTreeReaderValue<Int_t> mctruth(reader, "mctruth");
  TTreeReaderValue<Int_t> mcflag(reader, "mcflag");

  // ─── Zakresy korekcji (hard-coded, identyczne z cp_fit_final.cpp) ──────────
  const double CylBP_charged_lo = 3.60227, CylBP_charged_hi = 5.4366;
  const double CylDC_charged_lo = 23.4879, CylDC_charged_hi = 26.8633;
  const double SphBP_charged_lo = 5.57729, SphBP_charged_hi = 15.3962;
  const double CylBP_neutral_lo = 3.34375, CylBP_neutral_hi = 5.41215;
  const double CylDC_neutral_lo = 23.3831, CylDC_neutral_hi = 26.8272;
  const double SphBP_neutral_lo = 5.91582, SphBP_neutral_hi = 15.334;

  // ─── Histogramy ──────────────────────────────────────────────────────────────
  const double t_min = -90, t_max = 90, t_res = 1.5;
  const int    t_bins = (int)((t_max - t_min) / t_res);

  // dt histogramy per kanał
  std::unordered_map<std::string, TH1 *> hdt;
  for (const auto &ch : KLOE::channName)
  {
    std::string n = (std::string)ch.second;
    hdt[n] = new TH1F(("hdt_" + n).c_str(), (n + ";#Delta t [#tau_{S}];Events").c_str(),
                       t_bins, t_min, t_max);
    hdt[n]->SetLineColor(KLOE::channColor.at(ch.second));
    hdt[n]->SetLineWidth(2);
  }
  // Wersja z wagami korekcyjnymi (tylko Regeneracja)
  TH1F *hdt_RegenCorr = new TH1F("hdt_RegenCorr", "Regeneracja (po korekcji);#Delta t [#tau_{S}];Events",
                                   t_bins, t_min, t_max);
  hdt_RegenCorr->SetLineColor(KLOE::channColor.at("Regeneration"));
  hdt_RegenCorr->SetLineWidth(2);
  hdt_RegenCorr->SetLineStyle(2);

  // 2D: rho i R vs dt  (dla charged i neutral — Data, MC/Regen, po korekcji)
  const double r_min = 0, r_max = 50;
  const int    r_bins = 100;
  const int    t_bins_2d = (int)((t_max - t_min) / t_res);

  auto make2D = [&](TString name, TString title, TString yax) -> TH2F * {
    auto *h = new TH2F(name, title + ";#Delta t [#tau_{S}];" + yax,
                       t_bins_2d, t_min, t_max, r_bins, r_min, r_max);
    return h;
  };

  // Charged: rho i R
  TH2F *h2_rho_ch_data  = make2D("h2rhoChData",  "rho_{charged} — data",          "#rho_{ch} [cm]");
  TH2F *h2_rho_ch_regen = make2D("h2rhoChRegen", "rho_{charged} — Regeneration MC", "#rho_{ch} [cm]");
  TH2F *h2_R_ch_data    = make2D("h2RChData",    "R_{charged} — data",             "R_{ch} [cm]");
  TH2F *h2_R_ch_regen   = make2D("h2RChRegen",   "R_{charged} — Regeneration MC",   "R_{ch} [cm]");
  // Neutral: rho i R
  TH2F *h2_rho_ne_data  = make2D("h2rhoNeData",  "rho_{neutral} — data",           "#rho_{ne} [cm]");
  TH2F *h2_rho_ne_regen = make2D("h2rhoNeRegen", "rho_{neutral} — Regeneration MC", "#rho_{ne} [cm]");
  TH2F *h2_R_ne_data    = make2D("h2RNeData",    "R_{neutral} — data",             "R_{ne} [cm]");
  TH2F *h2_R_ne_regen   = make2D("h2RNeRegen",   "R_{neutral} — Regeneration MC",   "R_{ne} [cm]");

  // ─── Skalowanie luminozji ──────────────────────────────────────────────────
  Long64_t n_data = reader.GetEntries("mcflag == 0");
  Long64_t n_mc   = reader.GetEntries("mcflag == 1 && mctruth != -1 && mctruth != 0");
  double   lumi   = (n_mc > 0) ? (double)n_data / n_mc : 1.0;
  const double scaling_factor = 1.09;

  // ─── Elipsa cięć ──────────────────────────────────────────────────────────
  double u0 = -92.9524, v0 = 7.1644, su = 33.7633, sv = 42.0163, ecorr = 0.556;
  auto ellipse_cut = [=](double u, double v) {
    double du = u - u0, dv = v - v0;
    double inv = 1.0 / (1.0 - ecorr*ecorr);
    double d2  = inv * (du*du/(su*su) + dv*dv/(sv*sv) - 2*ecorr*du*dv/(su*sv));
    return std::sqrt(std::max(0.0, d2)) > 2.5;
  };

  // ─── Wagi korekcyjne 2D ───────────────────────────────────────────────────
  std::unordered_map<std::string, TH2 *> corr_mat;
  KloeTools::initialize_matrices_from_file("results/regeneration_cross_section_corr_factors.root", corr_mat);
  TH2 *hSph = corr_mat.count("spherical")    ? corr_mat["spherical"]    : nullptr;
  TH2 *hCyl = corr_mat.count("cylindrical")  ? corr_mat["cylindrical"]  : nullptr;

  // ─── Pętla po Eventsch ────────────────────────────────────────────────
  TVector3 kch_pos, kne_pos;

  while (reader.Next())
  {
    std::string ch = "Data";
    if (*mcflag == 1) {
      int tr = *mctruth;
      if (tr == -1 || tr == 0) continue;
      ch = KLOE::channName.at(tr).Data();
    }

    double dt = *time_ch_fit - *time_ne_fit;
    double dt_mc = *time_ch_mc - *time_ne_mc;

    bool global_cut = KloeTools::PassesGlobalCuts(KchrecFit, KnerecFit, Knerec, KchrecClosest,
                                                   trk1Fit, trk2Fit,
                                                   *Bx, *By, *Bz, *minv4gam, KnerecSix[5], ellipse_cut);
    if (!global_cut) continue;
    if (*mcflag == 1 && (*mctruth == -1 || *mctruth == 0)) continue;

    kch_pos.SetXYZ(Kchrec[6], Kchrec[7], Kchrec[8]);
    kne_pos.SetXYZ(Knerec[6], Knerec[7], Knerec[8]);
    double rhoCharged = kch_pos.Perp(), rCharged = kch_pos.Mag();
    double rhoNeutral = kne_pos.Perp(), rNeutral = kne_pos.Mag();

    // Waga Sygnału
    double sw = 1.0;
    if (ch == "Signal")
      sw = interf.interf_function(dt_mc) / interf.double_exponential(dt_mc);

    // Wypełnienie dt
    if (ch == "Signal")
      hdt[ch]->Fill(dt, sw);
    else
      hdt[ch]->Fill(dt);

    // Waga korekcyjna dla Regeneracji
    if (ch == "Regeneration")
    {
      bool CylBPCh = (rhoCharged > CylBP_charged_lo && rhoCharged < CylBP_charged_hi);
      bool CylDCCh = (rhoCharged > CylDC_charged_lo && rhoCharged < CylDC_charged_hi);
      bool SphBPCh = (rCharged   > SphBP_charged_lo && rCharged   < SphBP_charged_hi);
      bool CylBPNe = (rhoNeutral > CylBP_neutral_lo && rhoNeutral < CylBP_neutral_hi);
      bool CylDCNe = (rhoNeutral > CylDC_neutral_lo && rhoNeutral < CylDC_neutral_hi);
      bool SphBPNe = (rNeutral   > SphBP_neutral_lo && rNeutral   < SphBP_neutral_hi);

      struct Cand { TH2 *h; double var; };
      std::vector<Cand> cands;
      if (CylBPCh || CylDCCh) cands.push_back({hCyl, rhoCharged});
      if (SphBPCh)             cands.push_back({hSph, rCharged});
      if (CylBPNe || CylDCNe) cands.push_back({hCyl, rhoNeutral});
      if (SphBPNe)             cands.push_back({hSph, rNeutral});

      double best_w = 1.0, best_err = std::numeric_limits<double>::max();
      for (const auto &c : cands) {
        if (!c.h) continue;
        int b = c.h->FindBin(dt, c.var);
        double v = c.h->GetBinContent(b), e = c.h->GetBinError(b);
        if (v <= 0.0 || v > 15.0) continue;
        if (e < best_err) { best_err = e; best_w = v; }
      }
      hdt_RegenCorr->Fill(dt, best_w);

      // Histogramy 2D
      h2_rho_ch_regen->Fill(dt, rhoCharged);
      h2_R_ch_regen  ->Fill(dt, rCharged);
      h2_rho_ne_regen->Fill(dt, rhoNeutral);
      h2_R_ne_regen  ->Fill(dt, rNeutral);
    }

    if (ch == "Data")
    {
      h2_rho_ch_data->Fill(dt, rhoCharged);
      h2_R_ch_data  ->Fill(dt, rCharged);
      h2_rho_ne_data->Fill(dt, rhoNeutral);
      h2_R_ne_data  ->Fill(dt, rNeutral);
    }
  }

  // ─── Skalowanie MC ────────────────────────────────────────────────────────
  // Sygnał → normalizacja do liczby wejść (jak w standardowym flow)
  hdt["Signal"]->Scale(hdt["Signal"]->GetEntries() /
                        hdt["Signal"]->Integral(0, hdt["Signal"]->GetNbinsX()+1));

  // Wszystkie kanały MC × lumi × 1.09
  for (auto &kv : hdt) {
    if (kv.first == "Data") continue;
    kv.second->Scale(lumi * scaling_factor);
  }
  hdt_RegenCorr->Scale(lumi * scaling_factor);
  h2_rho_ch_regen->Scale(lumi * scaling_factor);
  h2_R_ch_regen  ->Scale(lumi * scaling_factor);
  h2_rho_ne_regen->Scale(lumi * scaling_factor);
  h2_R_ne_regen  ->Scale(lumi * scaling_factor);

  // ─── Budowanie sum MC ─────────────────────────────────────────────────────
  // MCsum_noRegen = Signal + Omega + 3pi0 + Semileptonic + Other
  TH1F *hMCsum_noRegen = (TH1F *)hdt["Signal"]->Clone("hMCsum_noRegen");
  hMCsum_noRegen->SetTitle("MC sum (bez regeneracji)");
  hMCsum_noRegen->SetLineColor(kGray+2);
  for (const auto &n : {"Omega","3pi0","Semileptonic","Other"})
    hMCsum_noRegen->Add(hdt[n]);

  // MCsum_withRegen = MCsum_noRegen + Regen (nieskalibrowane)
  TH1F *hMCsum_withRegen = (TH1F *)hMCsum_noRegen->Clone("hMCsum_withRegen");
  hMCsum_withRegen->SetTitle("MC sum (z Regeneracj#breve{a} surow#breve{a})");
  hMCsum_withRegen->SetLineColor(kRed+2);
  hMCsum_withRegen->Add(hdt["Regeneration"]);

  // MCsum_corrRegen = MCsum_noRegen + Regen skorygowana wagami
  TH1F *hMCsum_corrRegen = (TH1F *)hMCsum_noRegen->Clone("hMCsum_corrRegen");
  hMCsum_corrRegen->SetTitle("MC sum (z Regeneracj#breve{a} po korekcji)");
  hMCsum_corrRegen->SetLineColor(kGreen+2);
  hMCsum_corrRegen->Add(hdt_RegenCorr);

  // ─── Różnica data − MCsum_noRegen (wyizolowana Regeneracja z danych) ─────
  TH1F *hData_minusBkg = (TH1F *)hdt["Data"]->Clone("hData_minusBkg");
  hData_minusBkg->SetTitle("data #minus MC_{bkg} = wyizolowana Regeneracja");
  hData_minusBkg->SetLineColor(kBlack);
  hData_minusBkg->Add(hMCsum_noRegen, -1.0);

  // ─── Zapis do pliku ROOT ──────────────────────────────────────────────────
  TFile outRoot("img/chain_histos.root", "RECREATE");
  hdt["Data"]->Write();
  hdt["Regeneration"]->Write();
  hdt_RegenCorr->Write("hdt_RegenCorr");
  hMCsum_noRegen->Write();
  hMCsum_withRegen->Write();
  hMCsum_corrRegen->Write();
  hData_minusBkg->Write();
  h2_rho_ch_data->Write(); h2_rho_ch_regen->Write();
  h2_R_ch_data->Write();   h2_R_ch_regen->Write();
  h2_rho_ne_data->Write(); h2_rho_ne_regen->Write();
  h2_R_ne_data->Write();   h2_R_ne_regen->Write();
  outRoot.Close();

  // =========================================================================
  // STEP 1 — data vs MC sum bez Regeneracji i z Regeneracją (oba naraz)
  // =========================================================================
  {
    TCanvas *c = new TCanvas("c_step1", "Step 1", 900, 700);
    c->SetLeftMargin(0.13);

    double ymax = hdt["Data"]->GetMaximum() * 1.55;
    hdt["Data"]->GetYaxis()->SetRangeUser(0, ymax);
    hdt["Data"]->GetYaxis()->SetTitle("Events / 1.5 #tau_{S}");
    hdt["Data"]->SetMarkerStyle(20); hdt["Data"]->SetMarkerSize(0.8);
    hdt["Data"]->SetLineColor(kBlack);
    hdt["Data"]->Draw("PE");

    hMCsum_noRegen->SetLineColor(kAzure+1); hMCsum_noRegen->SetLineWidth(2);
    hMCsum_noRegen->Draw("HIST SAME");

    hMCsum_withRegen->SetLineColor(kRed+1); hMCsum_withRegen->SetLineWidth(2);
    hMCsum_withRegen->Draw("HIST SAME");

    // Dodaj też poszczególne kanały tła (cienkie linie)
    for (const auto &n : std::vector<std::string>{"Signal","Regeneration","Omega","3pi0","Semileptonic","Other"})
    {
      hdt[n]->SetLineWidth(1);
      hdt[n]->Draw("HIST SAME");
    }

    TLegend *leg = new TLegend(0.55, 0.48, 0.93, 0.92);
    leg->SetBorderSize(0);
    leg->AddEntry(hdt["Data"], "data", "pe");
    leg->AddEntry(hMCsum_noRegen, "MC sum (bez Regen)", "l");
    leg->AddEntry(hMCsum_withRegen, "MC sum (z Regen)", "l");
    for (const auto &n : std::vector<std::string>{"Signal","Regeneration","Omega","3pi0","Semileptonic","Other"})
      leg->AddEntry(hdt[n], KLOE::channTitle.at(n), "l");
    leg->Draw();

    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.035);
    tx.DrawLatex(0.15, 0.96, "Krok 1: data vs MC — comparison with and without Regeneration");
    c->Print("img/chain_step1_data_vs_mc.png");
    delete leg; delete c;
  }

  // =========================================================================
  // STEP 2 — data − MC_bkg (isolated Regeneration from data) vs Regen MC
  // =========================================================================
  {
    TCanvas *c = new TCanvas("c_step2", "Step 2", 900, 900);
    TPad *pUp   = new TPad("s2u","", 0, 0.30, 1, 1.00); pUp->SetBottomMargin(0.02); pUp->Draw();
    TPad *pDown = new TPad("s2d","", 0, 0.00, 1, 0.30); pDown->SetTopMargin(0.02); pDown->SetBottomMargin(0.35); pDown->Draw();

    pUp->cd();
    double ymax = std::max(hData_minusBkg->GetMaximum(), hdt["Regeneration"]->GetMaximum()) * 1.4;
    hData_minusBkg->GetYaxis()->SetRangeUser(-0.15*ymax, ymax);
    hData_minusBkg->GetYaxis()->SetTitle("Events / 1.5 #tau_{S}");
    hData_minusBkg->GetXaxis()->SetLabelSize(0);
    hData_minusBkg->SetMarkerStyle(20); hData_minusBkg->SetMarkerSize(0.8);
    hData_minusBkg->SetLineColor(kBlack);
    hData_minusBkg->Draw("PE");

    hdt["Regeneration"]->SetLineColor(kRed+1); hdt["Regeneration"]->SetLineWidth(2);
    hdt["Regeneration"]->Draw("HIST SAME");

    hdt_RegenCorr->SetLineColor(kGreen+2); hdt_RegenCorr->SetLineWidth(2); hdt_RegenCorr->SetLineStyle(1);
    hdt_RegenCorr->Draw("HIST SAME");

    TLegend *leg = new TLegend(0.7, 0.7, 0.93, 0.92);
    leg->SetBorderSize(0);
    leg->AddEntry(hData_minusBkg, "data #minus MC_{bkg}", "pe");
    leg->AddEntry(hdt["Regeneration"], "Regeneration MC (raw)", "l");
    leg->AddEntry(hdt_RegenCorr, "Regeneration MC (corrected)", "l");
    leg->Draw();

    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.033);
    tx.DrawLatex(0.13, 0.96, "Step 2: Isolated Regeneration from data vs MC Regen");

    // Residua (data-bkg) vs Regen_surowa
    pDown->cd();
    TH1D *hR2 = (TH1D *)hData_minusBkg->Clone("_r2");
    hR2->Add(hdt["Regeneration"], -1.0);
    int nb = hR2->GetNbinsX();
    for (int i = 1; i <= nb; ++i) {
      double mc = hdt["Regeneration"]->GetBinContent(i);
      double d  = hData_minusBkg->GetBinContent(i);
      double e  = std::sqrt(hData_minusBkg->GetBinError(i)*hData_minusBkg->GetBinError(i)
                            + hdt["Regeneration"]->GetBinError(i)*hdt["Regeneration"]->GetBinError(i));
      hR2->SetBinContent(i, (e > 0) ? (d-mc)/e : 0);
      hR2->SetBinError(i, (e > 0) ? 1.0 : 0.0);
    }
    hR2->SetTitle(";#Delta t [#tau_{S}];Pull");
    hR2->GetYaxis()->SetRangeUser(-4, 4);
    hR2->GetYaxis()->SetTitleSize(0.11); hR2->GetYaxis()->SetLabelSize(0.09);
    hR2->GetXaxis()->SetTitleSize(0.12); hR2->GetXaxis()->SetLabelSize(0.10);
    hR2->GetYaxis()->SetTitleOffset(0.42);
    hR2->SetMarkerStyle(20); hR2->SetMarkerSize(0.6); hR2->SetLineColor(kBlack);
    hR2->Draw("PE");
    double xmi = hR2->GetXaxis()->GetXmin(), xma = hR2->GetXaxis()->GetXmax();
    TLine *l0 = new TLine(xmi,0,xma,0); l0->SetLineColor(kRed); l0->SetLineStyle(2); l0->SetLineWidth(2); l0->Draw();

    c->Print("img/chain_step2_isolated_regen.png");
    delete hR2;
    delete leg;
    delete c; // canvas owns pUp/pDown
  }

  // =========================================================================
  // STEP 3 — data vs MC_z_Regen_surową (pull panel)
  // =========================================================================
  DrawWithRatio(hdt["Data"], hMCsum_withRegen,
                "MC sum (Regen raw)",
                "Events / 1.5 #tau_{S}",
                "img/chain_step3_residuals_raw_regen.png");

  // =========================================================================
  // STEP 4 — data vs MC_z_Regen_po_korekcji (pull panel)
  // =========================================================================
  DrawWithRatio(hdt["Data"], hMCsum_corrRegen,
                "MC sum (Regen corrected)",
                "Events / 1.5 #tau_{S}",
                "img/chain_step4_residuals_corr_regen.png");

  // =========================================================================
  // STEP 5 — Histogram 1D reszt (Step 3 vs Step 4) z dopasowaniem Gaussa
  // =========================================================================
  {
    TCanvas *c = new TCanvas("c_step5", "Step 5", 900, 550);
    c->Divide(2, 1);

    auto makePull = [&](TH1 *hD, TH1 *hM, TString name) -> TH1D * {
      TH1D *hp = new TH1D(name, ";Pull;Events", 41, -5, 5);
      for (int i = 1; i <= hD->GetNbinsX(); ++i) {
        double d = hD->GetBinContent(i), m = hM->GetBinContent(i);
        double e = std::sqrt(hD->GetBinError(i)*hD->GetBinError(i)+hM->GetBinError(i)*hM->GetBinError(i));
        if (e > 0) hp->Fill((d-m)/e);
      }
      return hp;
    };

    TH1D *hPull_raw  = makePull(hdt["Data"], hMCsum_withRegen, "_pull_raw");
    TH1D *hPull_corr = makePull(hdt["Data"], hMCsum_corrRegen, "_pull_corr");

    gStyle->SetOptStat(1111); gStyle->SetOptFit(1111);

    c->cd(1);
    hPull_raw->SetLineColor(kRed+1); hPull_raw->SetLineWidth(2);
    hPull_raw->Draw();
    hPull_raw->Fit("gaus", "Q");
    TLatex tx; tx.SetNDC(); tx.SetTextSize(0.04);
    tx.DrawLatex(0.15, 0.92, "Step 3 — Regen raw");

    c->cd(2);
    hPull_corr->SetLineColor(kGreen+2); hPull_corr->SetLineWidth(2);
    hPull_corr->Draw();
    hPull_corr->Fit("gaus", "Q");
    tx.DrawLatex(0.15, 0.92, "Step 4 — Regen corrected");

    c->Print("img/chain_step5_pull_distributions.png");
    delete hPull_raw; delete hPull_corr; delete c;
  }

  // =========================================================================
  // STEP 6 — Macierze 2D (spherical R i cylindrical rho) z zakresami
  //          dla charged i neutral — po 4 rysunki: Data / MC(Regen)
  // =========================================================================

  // Helper do rysowania TH2 z prostokątami zakresów i zapisem
  auto draw2DwithRanges = [&](TH2 *hD, TH2 *hMC,
                               double bpLo, double bpHi,
                               double dcLo, double dcHi,
                               TString varLabel, TString particleLabel,
                               TString outBase)
  {
    // --- Panel Data ---
    {
      TCanvas *c = new TCanvas("_c2d_d", "", 950, 720);
      c->SetRightMargin(0.15);
      hD->SetStats(kFALSE);
      hD->SetTitle("data — " + particleLabel + " " + varLabel + ";#Delta t [#tau_{S}];" + varLabel + " [cm]");
      hD->Draw("COLZ");

      auto drawBand = [&](double lo, double hi, int col) {
        double tmin = hD->GetXaxis()->GetXmin(), tmax = hD->GetXaxis()->GetXmax();
        TBox *b = new TBox(tmin, lo, tmax, hi);
        b->SetFillColorAlpha(col, 0.20); b->SetLineColor(col); b->SetLineWidth(2);
        b->Draw("L SAME");
        TLine *la = new TLine(tmin,lo,tmax,lo); la->SetLineColor(col); la->SetLineStyle(2); la->SetLineWidth(2); la->Draw();
        TLine *lb = new TLine(tmin,hi,tmax,hi); lb->SetLineColor(col); lb->SetLineStyle(2); lb->SetLineWidth(2); lb->Draw();
      };
      drawBand(bpLo, bpHi, kRed);
      if (dcLo >= 0) drawBand(dcLo, dcHi, kBlue);

      TH1F *lBP1 = new TH1F("_lBP1","",1,0,1); lBP1->SetFillColorAlpha(kRed,0.4); lBP1->SetLineColor(kRed);
      TH1F *lDC1 = nullptr;
      TLegend *leg = new TLegend(0.12, 0.78, 0.55, 0.92);
      leg->SetBorderSize(0); leg->SetFillColorAlpha(kWhite, 0.7);
      leg->AddEntry(lBP1, "BP range (beam pipe)", "f");
      if (dcLo >= 0) { lDC1 = new TH1F("_lDC1","",1,0,1); lDC1->SetFillColorAlpha(kBlue,0.4); lDC1->SetLineColor(kBlue); leg->AddEntry(lDC1, "DC range (drift chamber)", "f"); }
      leg->Draw();

      c->Print("img/" + outBase + "_data.png");
      delete lBP1; delete lDC1; delete leg; delete c;
    }
    // --- Panel Regen MC ---
    {
      TCanvas *c = new TCanvas("_c2d_mc", "", 950, 720);
      c->SetRightMargin(0.15);
      hMC->SetStats(kFALSE);
      hMC->SetTitle("Regeneration MC \u2014 " + particleLabel + " " + varLabel + ";#Delta t [#tau_{S}];" + varLabel + " [cm]");
      hMC->Draw("COLZ");

      auto drawBand = [&](double lo, double hi, int col) {
        double tmin = hMC->GetXaxis()->GetXmin(), tmax = hMC->GetXaxis()->GetXmax();
        TBox *b = new TBox(tmin, lo, tmax, hi);
        b->SetFillColorAlpha(col, 0.20); b->SetLineColor(col); b->SetLineWidth(2);
        b->Draw("L SAME");
        TLine *la = new TLine(tmin,lo,tmax,lo); la->SetLineColor(col); la->SetLineStyle(2); la->SetLineWidth(2); la->Draw();
        TLine *lb = new TLine(tmin,hi,tmax,hi); lb->SetLineColor(col); lb->SetLineStyle(2); lb->SetLineWidth(2); lb->Draw();
      };
      drawBand(bpLo, bpHi, kRed);
      if (dcLo >= 0) drawBand(dcLo, dcHi, kBlue);

      TH1F *lBP2 = new TH1F("_lBP2","",1,0,1); lBP2->SetFillColorAlpha(kRed,0.4); lBP2->SetLineColor(kRed);
      TH1F *lDC2 = nullptr;
      TLegend *leg = new TLegend(0.12, 0.78, 0.55, 0.92);
      leg->SetBorderSize(0); leg->SetFillColorAlpha(kWhite, 0.7);
      leg->AddEntry(lBP2, "Zakres BP (beam pipe)", "f");
      if (dcLo >= 0) { lDC2 = new TH1F("_lDC2","",1,0,1); lDC2->SetFillColorAlpha(kBlue,0.4); lDC2->SetLineColor(kBlue); leg->AddEntry(lDC2, "Zakres DC", "f"); }
      leg->Draw();

      c->Print("img/" + outBase + "_regenMC.png");
      delete lBP2; delete lDC2; delete leg; delete c;
    }
  };

  // rho charged: BP + DC
  draw2DwithRanges(h2_rho_ch_data, h2_rho_ch_regen,
                   CylBP_charged_lo, CylBP_charged_hi,
                   CylDC_charged_lo, CylDC_charged_hi,
                   "#rho", "charged",
                   "chain_step6_rho_charged");

  // R charged: tylko BP (spherical)
  draw2DwithRanges(h2_R_ch_data, h2_R_ch_regen,
                   SphBP_charged_lo, SphBP_charged_hi,
                   -1.0, -1.0,
                   "R", "charged",
                   "chain_step6_R_charged");

  // rho neutral: BP + DC
  draw2DwithRanges(h2_rho_ne_data, h2_rho_ne_regen,
                   CylBP_neutral_lo, CylBP_neutral_hi,
                   CylDC_neutral_lo, CylDC_neutral_hi,
                   "#rho", "neutral",
                   "chain_step6_rho_neutral");

  // R neutral: tylko BP
  draw2DwithRanges(h2_R_ne_data, h2_R_ne_regen,
                   SphBP_neutral_lo, SphBP_neutral_hi,
                   -1.0, -1.0,
                   "R", "neutral",
                   "chain_step6_R_neutral");

  // ─── Macierze korekcji z zakresami ────────────────────────────────────────
  if (hSph) DrawMatrixWithRanges(hSph, "R", "Macierz korekcji sferycznej (h_{ratio\\_R\\_dt})",
                                  SphBP_charged_lo, SphBP_charged_hi,
                                  SphBP_neutral_lo, SphBP_neutral_hi,
                                  "img/chain_step6_corrmat_spherical.png");
  if (hCyl) DrawMatrixWithRanges(hCyl, "rho", "Macierz korekcji cylindrycznej (h_{ratio\\_rho\\_dt})",
                                  CylBP_charged_lo, CylBP_charged_hi,
                                  CylDC_charged_lo, CylDC_charged_hi,
                                  "img/chain_step6_corrmat_cylindrical.png");

  std::cout << "\n=== Łańcuszek wizualizacji gotowy ===\n"
            << "  img/chain_step1_data_vs_mc.png\n"
            << "  img/chain_step2_isolated_regen.png\n"
            << "  img/chain_step3_residuals_raw_regen.png\n"
            << "  img/chain_step4_residuals_corr_regen.png\n"
            << "  img/chain_step5_pull_distributions.png\n"
            << "  img/chain_step6_rho_charged_{data,regenMC}.png\n"
            << "  img/chain_step6_R_charged_{data,regenMC}.png\n"
            << "  img/chain_step6_rho_neutral_{data,regenMC}.png\n"
            << "  img/chain_step6_R_neutral_{data,regenMC}.png\n"
            << "  img/chain_step6_corrmat_spherical.png\n"
            << "  img/chain_step6_corrmat_cylindrical.png\n"
            << "  img/chain_histos.root (wszystkie histogramy)\n";
}
