#include <Rcpp.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

// Manual chromVAR deviation kernel (mathematically identical to
// chromVAR::computeDeviations with a shared background set).
//
// Inputs (all 0-based CSC/CSR index vectors except Bg which is 1-based):
//   Mp, Mi : motifs x peaks CSC of the binary motif incidence matrix M
//            (motif m matches peaks Mi[Mp[m]..Mp[m+1]-1])
//   Bg     : nP x NBG integer matrix (column-major vector), Bg[i + b*nP] =
//            1-based index of the background peak matched to peak i in set b
//   Ap, Ai, Ax : peaks x cells CSC of aggregated counts (agg)
//   nM     : number of motifs, NBG : number of background sets, nP : peaks
//
// Per cell c and motif m:
//   observed_m,c  = sum_{i in P_m} cnt[i,c]
//   bg_m,b,c      = sum_{i in P_m} cnt[Bg[i,b], c]
//   dev_m,c       = (observed - mean_b bg) / sd_b bg        (sd floored at 1e-12)
// Returns nM x nC matrix of raw deviations (z-scoring done in R afterwards).

// [[Rcpp::export]]
NumericMatrix chromvar_dev_kernel(IntegerVector Mp, IntegerVector Mi,
                                  IntegerVector Bg,
                                  IntegerVector Ap, IntegerVector Ai,
                                  NumericVector Ax,
                                  int nP, int nM, int NBG) {
  int nC = Ap.size() - 1;

  // ---- CSR: peak -> motifs containing it (transpose of M) ----
  std::vector<int> pmPtr(nP + 1, 0);
  for (int k = 0; k < Mi.size(); k++) pmPtr[Mi[k] + 1]++;
  for (int i = 0; i < nP; i++) pmPtr[i + 1] += pmPtr[i];
  std::vector<int> pmFill(pmPtr.begin(), pmPtr.end());
  std::vector<int> pmList(Mi.size());
  for (int m = 0; m < nM; m++)
    for (int k = Mp[m]; k < Mp[m + 1]; k++)
      pmList[pmFill[Mi[k]]++] = m;

  // ---- inverse background CSR per set b: j -> {i : Bg[i,b] == j} ----
  std::vector<int> bgPtr((size_t)(nP + 1) * NBG, 0);
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgPtr[base + j + 1]++;
    }
    for (int j = 0; j < nP; j++) bgPtr[base + j + 1] += bgPtr[base + j];
  }
  std::vector<int> bgFill(bgPtr.begin(), bgPtr.end());
  std::vector<int> bgList((size_t)NBG * (nP + 1));
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgList[base + bgFill[base + j]++] = i;
    }
  }

  // ---- main per-cell loop ----
  std::vector<double> x(nP, 0.0);
  std::vector<double> obs(nM), bgv((size_t)nM * NBG);
  NumericMatrix out(nM, nC);

  for (int c = 0; c < nC; c++) {
    std::fill(x.begin(), x.end(), 0.0);
    for (int k = Ap[c]; k < Ap[c + 1]; k++) x[Ai[k]] = Ax[k];

    std::fill(obs.begin(), obs.end(), 0.0);
    std::fill(bgv.begin(), bgv.end(), 0.0);

    for (int k = Ap[c]; k < Ap[c + 1]; k++) {
      double v = Ax[k];
      int j = Ai[k];
      // observed: peak j contributes to every motif that matches it
      for (int t = pmPtr[j]; t < pmPtr[j + 1]; t++)
        obs[pmList[t]] += v;
      // backgrounds: peak j is the background stand-in of peaks i in set b
      for (int b = 0; b < NBG; b++) {
        int base = b * (nP + 1);
        int off = b * nM;
        for (int idx = base + bgPtr[base + j]; idx < base + bgPtr[base + j + 1]; idx++) {
          int i = bgList[idx];
          for (int t = pmPtr[i]; t < pmPtr[i + 1]; t++)
            bgv[off + pmList[t]] += v;
        }
      }
    }

    for (int m = 0; m < nM; m++) {
      double mean = 0.0, e2 = 0.0;
      for (int b = 0; b < NBG; b++) {
        double v = bgv[(size_t)b * nM + m];
        mean += v; e2 += v * v;
      }
      mean /= NBG; e2 /= NBG;
      double var = e2 - mean * mean;
      if (var < 1e-12) var = 1e-12;
      out(m, c) = (obs[m] - mean) / std::sqrt(var);
    }
  }
  return out;
}

// [[Rcpp::export]]
List chromvar_debug_cell(IntegerVector Mp, IntegerVector Mi,
                         IntegerVector Bg,
                         IntegerVector Ap, IntegerVector Ai,
                         NumericVector Ax,
                         int nP, int nM, int NBG, int c0) {
  // rebuild CSR/inverse structures (same as main kernel)
  std::vector<int> pmPtr(nP + 1, 0);
  for (int k = 0; k < Mi.size(); k++) pmPtr[Mi[k] + 1]++;
  for (int i = 0; i < nP; i++) pmPtr[i + 1] += pmPtr[i];
  std::vector<int> pmFill(pmPtr.begin(), pmPtr.end());
  std::vector<int> pmList(Mi.size());
  for (int m = 0; m < nM; m++)
    for (int k = Mp[m]; k < Mp[m + 1]; k++)
      pmList[pmFill[Mi[k]]++] = m;

  std::vector<int> bgPtr((size_t)(nP + 1) * NBG, 0);
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgPtr[base + j + 1]++;
    }
    for (int j = 0; j < nP; j++) bgPtr[base + j + 1] += bgPtr[base + j];
  }
  std::vector<int> bgFill(bgPtr.begin(), bgPtr.end());
  std::vector<int> bgList((size_t)NBG * (nP + 1));
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgList[base + bgFill[base + j]++] = i;
    }
  }

  std::vector<double> x(nP, 0.0);
  std::vector<double> obs(nM, 0.0), bgv((size_t)nM * NBG, 0.0);
  for (int k = Ap[c0]; k < Ap[c0 + 1]; k++) x[Ai[k]] = Ax[k];
  for (int k = Ap[c0]; k < Ap[c0 + 1]; k++) {
    double v = Ax[k]; int j = Ai[k];
    for (int t = pmPtr[j]; t < pmPtr[j + 1]; t++) obs[pmList[t]] += v;
    for (int b = 0; b < NBG; b++) {
      int base = b * (nP + 1);
      int off = b * nM;
      for (int idx = base + bgPtr[base + j]; idx < base + bgPtr[base + j + 1]; idx++) {
        int i = bgList[idx];
        for (int t = pmPtr[i]; t < pmPtr[i + 1]; t++) bgv[off + pmList[t]] += v;
      }
    }
  }
  NumericMatrix bgm(nM, NBG);
  for (int m = 0; m < nM; m++)
    for (int b = 0; b < NBG; b++) bgm(m, b) = bgv[(size_t)b * nM + m];
  return List::create(Named("obs") = wrap(obs), Named("bg") = bgm);
}

// [[Rcpp::export]]
IntegerVector bg_inv_debug(IntegerVector Bg, int nP, int NBG, int j0, int b0) {
  std::vector<int> bgPtr((size_t)(nP + 1) * NBG, 0);
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgPtr[base + j + 1]++;
    }
    for (int j = 0; j < nP; j++) bgPtr[base + j + 1] += bgPtr[base + j];
  }
  std::vector<int> bgFill(bgPtr.begin(), bgPtr.end());
  std::vector<int> bgList((size_t)NBG * (nP + 1));
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgList[base + bgFill[base + j]++] = i;
    }
  }
  int base = b0 * (nP + 1);
  int n = bgPtr[base + j0 + 1] - bgPtr[base + j0];
  IntegerVector out(n);
  for (int idx = 0; idx < n; idx++) out[idx] = bgList[base + bgPtr[base + j0] + idx] + 1;
  return out;
}

// [[Rcpp::export]]
List bg_dump(IntegerVector Bg, int nP, int NBG) {
  std::vector<int> bgPtr((size_t)(nP + 1) * NBG, 0);
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgPtr[base + j + 1]++;
    }
    for (int j = 0; j < nP; j++) bgPtr[base + j + 1] += bgPtr[base + j];
  }
  std::vector<int> bgFill(bgPtr.begin(), bgPtr.end());
  std::vector<int> bgList((size_t)NBG * (nP + 1));
  for (int b = 0; b < NBG; b++) {
    int base = b * (nP + 1);
    for (int i = 0; i < nP; i++) {
      int j = Bg[i + b * nP] - 1;
      bgList[base + bgFill[base + j]++] = i;
    }
  }
  IntegerVector ptr = wrap(bgPtr); IntegerVector lst = wrap(bgList);
  ptr.attr("dim") = IntegerVector::create(nP + 1, NBG);
  return List::create(Named("ptr") = ptr, Named("list") = lst);
}
