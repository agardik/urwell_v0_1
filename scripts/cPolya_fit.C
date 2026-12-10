// Semi-log weighted least-squares Polya fit to Garfield++ gain data.
//
// Usage:
//   root -l 'cPolya_fit.C("urwell_output.root")'
//   root -l 'cPolya_fit.C("urwell_output.root","gainRawTree","rawGain",200)'
//   root -l 'cPolya_fit.C("urwell_output.root","gainRawTree","rawGain",200,10)
//
// Arguments:
//   fileName   : ROOT input file
//   treeName   : TTree containing the gain distribution
//   branchName : gain branch; "" selects the first branch
//   nBins      : approximate number of histogram bins
//   gainMin    : minimum bin-center gain included in the fit
//
// Fit method:
//   Minimize weighted least squares in log space:
//
//      y_i = ln(n_i)
//      f_i = ln(N * binWidth * P(G_i))
//
//   sigma(ln(n_i)) ~= 1/sqrt(n_i)
//
// Only bins with positive counts are fitted. Zero-count bins
// cannot be logarithmically transformed and are excluded.
//
// Polya parameters:
//   [0] = ln(N), where N is the normalization
//   [1] = mean gain Gbar
//   [2] = theta
//   [3] = bin width (fixed)
//
// Output:
//   cPolya_semilog_fit.png
//   cPolya_semilog_fit.pdf

#include "TFile.h"
#include "TTree.h"
#include "TBranch.h"
#include "TObjArray.h"
#include "TROOT.h"
#include "TH1D.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TGraphErrors.h"
#include "TFitResultPtr.h"
#include "TMath.h"
#include "TStyle.h"
#include "TString.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

// ------------------------------------------------------------
// Log of expected Polya counts per histogram bin.
//
// p[0] = ln(N)
// p[1] = mean gain
// p[2] = theta
// p[3] = bin width
//
// Expected count at bin center G:
//   mu(G) = N * binWidth * P(G)
//
// The fit minimizes residuals between ln(observed counts)
// and ln(expected counts).
// ------------------------------------------------------------
double logPolyaCounts(double *x, double *p)
{
    const double G       = x[0];
    const double logN    = p[0];
    const double Gbar    = p[1];
    const double theta   = p[2];
    const double binW    = p[3];

    if (G <= 0.0 || Gbar <= 0.0 ||
        theta <= -1.0 || binW <= 0.0)
        return -1.e100;

    const double a = theta + 1.0;

    const double logPDF =
          a * std::log(a)
        - TMath::LnGamma(a)
        + theta * std::log(G / Gbar)
        - a * G / Gbar
        - std::log(Gbar);

    return logN + std::log(binW) + logPDF;
}

// ------------------------------------------------------------
// Expected Polya counts per bin, for plotting on the original
// histogram. Uses exactly the parameters from the log fit.
// ------------------------------------------------------------
double polyaCounts(double *x, double *p)
{
    const double logMu = logPolyaCounts(x, p);

    if (logMu < -700.0)
        return 0.0;

    if (logMu > 700.0)
        return 1.e300;

    return std::exp(logMu);
}

// ------------------------------------------------------------
// Main macro
// ------------------------------------------------------------
void cPolya_fit(
    const char *fileName = "urwell_output.root",
    const char *treeName = "gainRawTree",
    const char *branchName = "rawGain",
    int nBins = 200,
    double gainMin = 0.0)
{
    // --------------------------------------------------------
    // Open input file
    // --------------------------------------------------------
    TFile *file = TFile::Open(fileName, "READ");

    if (!file || file->IsZombie()) {
        std::cerr << "ERROR: Cannot open file: "
                  << fileName << std::endl;
        return;
    }

    TTree *tree = dynamic_cast<TTree *>(file->Get(treeName));

    if (!tree) {
        std::cerr << "ERROR: Tree not found: "
                  << treeName << std::endl;
        tree->Print();
        return;
    }

    // --------------------------------------------------------
    // Resolve branch
    // --------------------------------------------------------
    std::string branch = branchName ? branchName : "";

    if (branch.empty()) {
        TObjArray *branches = tree->GetListOfBranches();

        if (!branches || branches->GetEntries() == 0) {
            std::cerr << "ERROR: Tree contains no branches."
                      << std::endl;
            return;
        }

        branch = branches->At(0)->GetName();
    }

    if (!tree->GetBranch(branch.c_str())) {
        std::cerr << "ERROR: Branch not found: "
                  << branch << std::endl;
        tree->Print();
        return;
    }

    std::cout << "\n========================================\n"
              << "      SEMI-LOG LEAST-SQUARES POLYA FIT\n"
              << "========================================\n"
              << "File:   " << fileName << "\n"
              << "Tree:   " << treeName << "\n"
              << "Branch: " << branch << "\n"
              << "Entries: " << tree->GetEntries() << "\n";

    // --------------------------------------------------------
    // Find the gain range
    // --------------------------------------------------------
    const double rawMin = tree->GetMinimum(branch.c_str());
    const double rawMax = tree->GetMaximum(branch.c_str());

    if (!std::isfinite(rawMin) ||
        !std::isfinite(rawMax) ||
        rawMax <= 0.0) {
        std::cerr << "ERROR: Invalid gain range: "
                  << rawMin << " to " << rawMax << "\n";
        return;
    }

    // Detect integer-valued gain data.
    const bool integerGain =
        std::abs(rawMin - std::round(rawMin)) < 1.e-6 &&
        std::abs(rawMax - std::round(rawMax)) < 1.e-6;

    // For integer gains use half-integer bin edges.
    const double histLo = integerGain ? 0.5 : 0.0;

    double histHi;

    if (integerGain) {
        histHi = rawMax + 0.5;
    } else {
        histHi = rawMax +
            std::max(1.e-9, std::abs(rawMax) * 1.e-9);
    }

    nBins = std::max(20, nBins);

    int binWidth = 1;
    int actualBins = nBins;
    double finalHi = histHi;

    if (integerGain) {
        binWidth = std::max(
            1,
            static_cast<int>(
                std::ceil((histHi - histLo) / nBins)
            )
        );

        actualBins = std::max(
            1,
            static_cast<int>(
                std::ceil((histHi - histLo) / binWidth)
            )
        );

        finalHi = histLo + actualBins * binWidth;
    }

    // --------------------------------------------------------
    // Create and fill histogram.
    //
    // Keep the histogram attached to gROOT so TTree::Draw finds
    // and fills this exact histogram.
    // --------------------------------------------------------
    gROOT->cd();

    static unsigned long counter = 0;
    ++counter;

    const std::string histName =
        "h_cPolya_" + std::to_string(counter);

    TH1D *h = new TH1D(
        histName.c_str(),
        ";Gain (electrons per primary electron);Entries",
        actualBins, histLo, finalHi
    );

    h->SetDirectory(gROOT);

    const std::string drawExpr =
        branch + ">>" + histName;

    const std::string selection =
        "(" + branch + ">0)";

    const Long64_t selected = tree->Draw(
        drawExpr.c_str(),
        selection.c_str(),
        "goff"
    );

    const double positiveEntries = h->GetEntries();

    std::cout << "TTree::Draw selected: "
              << selected << "\n"
              << "Histogram entries: "
              << positiveEntries << "\n"
              << "Histogram bins: "
              << actualBins << "\n"
              << "Bin width: "
              << h->GetBinWidth(1) << "\n";

    if (positiveEntries < 10) {
        std::cerr
            << "ERROR: Fewer than 10 positive-gain entries.\n"
            << "Check the branch values and type:\n";
        tree->Print();
        tree->Scan(branch.c_str(), "", "", 20);
        return;
    }

    const double binW = h->GetBinWidth(1);
    const double sampleMean = h->GetMean();
    const double sampleRMS  = h->GetRMS();

    // --------------------------------------------------------
    // Select populated bins for the logarithmic fit.
    //
    // Empty bins have no defined logarithm and are omitted.
    // The approximate log-count error is 1/sqrt(n).
    // --------------------------------------------------------
    const double fitLo = std::max(histLo, gainMin);
    const double fitHi = finalHi;

    TGraphErrors *graph = new TGraphErrors();
    graph->SetName(
        ("g_cPolya_log_" + std::to_string(counter)).c_str()
    );
    graph->SetTitle(
        ";Gain (electrons per primary electron);ln(Entries)"
    );

    int nPoints = 0;

    for (int ibin = 1; ibin <= h->GetNbinsX(); ++ibin) {
        const double x = h->GetBinCenter(ibin);
        const double n = h->GetBinContent(ibin);

        if (x < fitLo || x >= fitHi || n <= 0.0)
            continue;

        const double logN = std::log(n);
        const double errLogN = 1.0 / std::sqrt(n);

        graph->SetPoint(nPoints, x, logN);
        graph->SetPointError(nPoints, 0.0, errLogN);

        ++nPoints;
    }

    std::cout << "Fit range: [" << fitLo
              << ", " << fitHi << "]\n"
              << "Populated bins in fit: "
              << nPoints << "\n"
              << "Sample mean: " << sampleMean << "\n"
              << "Sample RMS: " << sampleRMS << "\n";

    if (nPoints < 5) {
        std::cerr
            << "ERROR: Too few populated bins for the fit.\n";
        return;
    }

    // --------------------------------------------------------
    // Configure the logarithmic Polya fit
    // --------------------------------------------------------
    const std::string logFitName =
        "f_cPolya_log_" + std::to_string(counter);

    TF1 *logFit = new TF1(
        logFitName.c_str(),
        logPolyaCounts,
        fitLo, fitHi, 4
    );

    logFit->SetParNames(
        "lnN", "MeanGain", "Theta", "BinWidth"
    );

    logFit->SetParameters(
        std::log(positiveEntries),
        std::max(sampleMean, 1.e-6),
        1.0,
        binW
    );

    // Parameter bounds.
    logFit->SetParLimits(
        0,
        std::log(1.e-6),
        std::log(std::max(1.0, positiveEntries) * 1.e8)
    );

    logFit->SetParLimits(
        1,
        1.e-6,
        std::max(1.e6, rawMax * 100.0)
    );

    logFit->SetParLimits(2, -0.95, 30.0);

    // Bin width is a known constant, not a fitted parameter.
    logFit->FixParameter(3, binW);

    logFit->SetLineColor(kRed + 1);
    logFit->SetLineWidth(3);

    // R: use the defined fit range
    // Q: quiet fit
    // S: retain fit result
    //
    // TGraphErrors uses weighted chi-square minimization.
    TFitResultPtr fitResult = graph->Fit(
        logFit,
        "RQS"
    );

    const int fitStatus = fitResult;

    const double logN = logFit->GetParameter(0);
    const double N = std::exp(logN);

    const double errLogN = logFit->GetParError(0);
    const double errN = N * errLogN;

    const double Gbar = logFit->GetParameter(1);
    const double errGbar = logFit->GetParError(1);

    const double theta = logFit->GetParameter(2);
    const double errTheta = logFit->GetParError(2);

    const double chi2 = logFit->GetChisquare();
    const int ndf = logFit->GetNDF();

    const double reducedChi2 =
        ndf > 0 ? chi2 / ndf : 0.0;

    const double pvalue =
        ndf > 0 ? TMath::Prob(chi2, ndf) : 0.0;

    std::cout << "\n============== FIT RESULTS ==============\n"
              << "Fit status = " << fitStatus << "\n"
              << "N           = " << N
              << " +/- " << errN << "\n"
              << "Mean gain   = " << Gbar
              << " +/- " << errGbar << "\n"
              << "Theta       = " << theta
              << " +/- " << errTheta << "\n"
              << "Chi2        = " << chi2 << "\n"
              << "NDF         = " << ndf << "\n"
              << "Chi2/NDF    = " << reducedChi2 << "\n"
              << "p-value     = " << pvalue << "\n"
              << "=========================================\n";

    if (fitStatus != 0) {
        std::cerr
            << "WARNING: Fit did not converge cleanly. "
            << "Inspect the fitted curve and parameter limits.\n";
    }

    // --------------------------------------------------------
    // Construct count-space Polya curve for the top panel.
    // Uses the same fitted parameters as the log-space fit.
    // --------------------------------------------------------
    const std::string countFitName =
        "f_cPolya_counts_" + std::to_string(counter);

    TF1 *countFit = new TF1(
        countFitName.c_str(),
        polyaCounts,
        histLo, finalHi, 4
    );

    countFit->SetParameters(
        logFit->GetParameter(0),
        logFit->GetParameter(1),
        logFit->GetParameter(2),
        binW
    );

    countFit->SetLineColor(kRed + 1);
    countFit->SetLineWidth(3);
    countFit->SetNpx(1000);

    // --------------------------------------------------------
    // Pulls in log space:
    //
    // pull = [ln(n) - ln(mu)] / [1/sqrt(n)]
    // --------------------------------------------------------
    TGraphErrors *pulls = new TGraphErrors();
    pulls->SetName(
        ("g_cPolya_pulls_" + std::to_string(counter)).c_str()
    );
    pulls->SetTitle(";Gain (electrons per primary electron);Log-space pull");

    int nPulls = 0;

    for (int i = 0; i < nPoints; ++i) {
        double x, y;
        graph->GetPoint(i, x, y);

        const double err = graph->GetErrorY(i);
        if (err <= 0.0)
            continue;

        const double predictedLog = logFit->Eval(x);
        const double pull = (y - predictedLog) / err;

        pulls->SetPoint(nPulls, x, pull);
        pulls->SetPointError(nPulls, 0.0, 0.0);

        ++nPulls;
    }


// ------------------------------------------------------------
// Second canvas: LINEAR y-axis
// Match the semi-log canvas styling and layout.
// ------------------------------------------------------------
gStyle->SetOptStat(0);

TCanvas *cLinear = new TCanvas(
    "cPolyaLinear",
    "Linear-scale Polya fit",
    1100, 850
);

TPad *pLinear1 = new TPad(
    "cPolyaLinear_top", "", 0.0, 0.30, 1.0, 1.0
);

TPad *pLinear2 = new TPad(
    "cPolyaLinear_bottom", "", 0.0, 0.0, 1.0, 0.30
);

pLinear1->SetBottomMargin(0.02);
pLinear1->SetLeftMargin(0.13);
pLinear1->SetRightMargin(0.05);

pLinear2->SetTopMargin(0.03);
pLinear2->SetBottomMargin(0.32);
pLinear2->SetLeftMargin(0.13);
pLinear2->SetRightMargin(0.05);

pLinear1->Draw();
pLinear2->Draw();

// ------------------------------------------------------------
// Top panel: linear-scale histogram and fitted curve
// ------------------------------------------------------------
pLinear1->cd();
pLinear1->SetLogy(false);

// Apply EXACTLY the same histogram styling as the log plot.
h->SetLineColor(kBlue + 1);
h->SetLineWidth(2);
h->SetFillColorAlpha(kAzure - 3, 0.30);

// Linear axis must start at zero.
// Keep the same binning and histogram as the log canvas.
h->SetMinimum(0.0);
h->SetMaximum(std::max(1.15 * h->GetMaximum(), 1.0));

h->GetXaxis()->SetLabelSize(0);
h->GetYaxis()->SetTitle("Entries");
h->GetYaxis()->SetTitleSize(0.045);
h->GetYaxis()->SetTitleOffset(1.2);

h->Draw("HIST");

// The same count-space curve fitted in log space.
countFit->SetLineColor(kRed + 1);
countFit->SetLineWidth(3);
countFit->SetNpx(1000);
countFit->Draw("SAME");

// Same legend styling as the semi-log plot.
TLegend *legLinear = new TLegend(
    0.55, 0.70, 0.89, 0.89
);

legLinear->SetBorderSize(0);
legLinear->SetFillStyle(1001);
legLinear->SetFillColor(kWhite);

legLinear->AddEntry(
    h, "Simulated gain distribution", "f"
);

legLinear->AddEntry(
    countFit, "Semi-log LS Polya fit", "l"
);

legLinear->Draw();

// Fit annotations.
TLatex textLinear;
textLinear.SetNDC();
textLinear.SetTextSize(0.031);

textLinear.DrawLatex(
    0.55, 0.64,
    Form("#bar{G} = %.2f #pm %.2f", Gbar, errGbar)
);

textLinear.DrawLatex(
    0.55, 0.59,
    Form("#theta = %.3f #pm %.3f", theta, errTheta)
);

textLinear.DrawLatex(
    0.55, 0.54,
    Form("Sample mean = %.2f", sampleMean)
);

textLinear.DrawLatex(
    0.55, 0.49,
    Form("Sample RMS = %.2f", sampleRMS)
);

textLinear.DrawLatex(
    0.55, 0.44,
    Form("#chi^{2}/ndf = %.1f / %d = %.3f",
         chi2, ndf, reducedChi2)
);

textLinear.DrawLatex(
    0.55, 0.39,
    Form("p-value = %.4g", pvalue)
);

// Optional gain cut marker.
if (gainMin > histLo) {
    TLine *cutLinear = new TLine(
        gainMin, 0.0,
        gainMin, h->GetMaximum()
    );

    cutLinear->SetLineStyle(2);
    cutLinear->SetLineColor(kGray + 2);
    cutLinear->Draw();
}

// ------------------------------------------------------------
// Bottom panel: identical log-space residuals
// ------------------------------------------------------------
pLinear2->cd();

pulls->SetMarkerStyle(20);
pulls->SetMarkerSize(0.65);
pulls->SetMarkerColor(kBlue + 1);
pulls->SetLineColor(kBlue + 1);

pulls->SetTitle(
    ";Gain (electrons per primary electron);Log-space pull"
);

pulls->Draw("AP");

pulls->GetXaxis()->SetLimits(histLo, finalHi);
pulls->GetYaxis()->SetRangeUser(-5.0, 5.0);

pulls->GetXaxis()->SetTitleSize(0.11);
pulls->GetXaxis()->SetLabelSize(0.09);

pulls->GetYaxis()->SetTitleSize(0.10);
pulls->GetYaxis()->SetLabelSize(0.08);
pulls->GetYaxis()->SetTitleOffset(0.55);
pulls->GetYaxis()->SetNdivisions(505);

TLine *zeroLinear = new TLine(
    histLo, 0.0, finalHi, 0.0
);

zeroLinear->SetLineColor(kRed + 1);
zeroLinear->SetLineWidth(2);
zeroLinear->Draw();

TLine *plus3Linear = new TLine(
    histLo, 3.0, finalHi, 3.0
);

TLine *minus3Linear = new TLine(
    histLo, -3.0, finalHi, -3.0
);

plus3Linear->SetLineStyle(2);
minus3Linear->SetLineStyle(2);
plus3Linear->SetLineColor(kGray + 2);
minus3Linear->SetLineColor(kGray + 2);

plus3Linear->Draw();
minus3Linear->Draw();

cLinear->Update();

cLinear->SaveAs("cPolya_linear_fit.png");
cLinear->SaveAs("cPolya_linear_fit.pdf");

std::cout << "Saved linear-scale plots:\n"
          << "  cPolya_linear_fit.png\n"
          << "  cPolya_linear_fit.pdf\n";


    // --------------------------------------------------------
    // Canvas
    // --------------------------------------------------------
    gStyle->SetOptStat(0);

    TCanvas *c = new TCanvas(
        "cPolya",
        "Semi-log least-squares Polya fit",
        1100, 850
    );

    TPad *p1 = new TPad("cPolya_top", "", 0.0, 0.30, 1.0, 1.0);
    TPad *p2 = new TPad("cPolya_bottom", "", 0.0, 0.0, 1.0, 0.30);

    p1->SetBottomMargin(0.02);
    p1->SetLeftMargin(0.13);
    p1->SetRightMargin(0.05);

    p2->SetTopMargin(0.03);
    p2->SetBottomMargin(0.32);
    p2->SetLeftMargin(0.13);
    p2->SetRightMargin(0.05);

    p1->Draw();
    p2->Draw();

    // --------------------------------------------------------
    // Top pad: semi-log gain histogram and fitted curve
    // --------------------------------------------------------
    p1->cd();
    p1->SetLogy(true);

    h->SetLineColor(kBlue + 1);
    h->SetLineWidth(2);
    h->SetFillColorAlpha(kAzure - 3, 0.30);

    h->SetMinimum(0.5);
    h->SetMaximum(std::max(5.0, h->GetMaximum() * 30.0));

    h->GetXaxis()->SetLabelSize(0);
    h->GetYaxis()->SetTitle("Entries");
    h->GetYaxis()->SetTitleSize(0.045);
    h->GetYaxis()->SetTitleOffset(1.2);

    h->Draw("HIST");
    countFit->Draw("SAME");

    TLegend *leg = new TLegend(0.55, 0.70, 0.89, 0.89);
    leg->SetBorderSize(0);
    leg->SetFillStyle(1001);
    leg->SetFillColor(kWhite);

    leg->AddEntry(h, "Simulated gain distribution", "f");
    leg->AddEntry(countFit, "Semi-log LS Polya fit", "l");
    leg->Draw();

    TLatex txt;
    txt.SetNDC();
    txt.SetTextSize(0.031);

    txt.DrawLatex(
        0.55, 0.64,
        Form("#bar{G} = %.2f #pm %.2f", Gbar, errGbar)
    );

    txt.DrawLatex(
        0.55, 0.59,
        Form("#theta = %.3f #pm %.3f", theta, errTheta)
    );

    txt.DrawLatex(
        0.55, 0.54,
        Form("Sample mean = %.2f", sampleMean)
    );

    txt.DrawLatex(
        0.55, 0.49,
        Form("Sample RMS = %.2f", sampleRMS)
    );

    txt.DrawLatex(
    0.55, 0.44,
    Form("#chi^{2}/ndf = %.1f / %d = %.3f",
         chi2, ndf, reducedChi2)
        );

    txt.DrawLatex(
    0.55, 0.39,
    Form("p-value = %.4g", pvalue)
);

    if (gainMin > histLo) {
        TLine *cutLine = new TLine(
            gainMin, 0.5,
            gainMin, h->GetMaximum()
        );

        cutLine->SetLineStyle(2);
        cutLine->SetLineColor(kGray + 2);
        cutLine->Draw();
    }

    

    // --------------------------------------------------------
    // Bottom pad: standardized log-space residuals
    // --------------------------------------------------------
    p2->cd();

    pulls->SetMarkerStyle(20);
    pulls->SetMarkerSize(0.65);
    pulls->SetMarkerColor(kBlue + 1);
    pulls->SetLineColor(kBlue + 1);

    pulls->Draw("AP");

    pulls->GetXaxis()->SetLimits(histLo, finalHi);
    pulls->GetYaxis()->SetRangeUser(-5.0, 5.0);

    pulls->GetXaxis()->SetTitleSize(0.11);
    pulls->GetXaxis()->SetLabelSize(0.09);
    pulls->GetYaxis()->SetTitleSize(0.10);
    pulls->GetYaxis()->SetLabelSize(0.08);
    pulls->GetYaxis()->SetTitleOffset(0.55);
    pulls->GetYaxis()->SetNdivisions(505);

    TLine *zero = new TLine(histLo, 0, finalHi, 0);
    zero->SetLineColor(kRed + 1);
    zero->SetLineWidth(2);
    zero->Draw();

    TLine *plus3 = new TLine(histLo, 3, finalHi, 3);
    TLine *minus3 = new TLine(histLo, -3, finalHi, -3);

    plus3->SetLineStyle(2);
    minus3->SetLineStyle(2);
    plus3->SetLineColor(kGray + 2);
    minus3->SetLineColor(kGray + 2);

    plus3->Draw();
    minus3->Draw();

    c->Update();

    c->SaveAs("cPolya_semilog_fit.png");
    c->SaveAs("cPolya_semilog_fit.pdf");

    std::cout << "\nSaved:\n"
              << "  cPolya_semilog_fit.png\n"
              << "  cPolya_semilog_fit.pdf\n";
}