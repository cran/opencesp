#include <vector>
#include <algorithm>
#include <cmath>
#include <memory>
#include <cstdint>

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

struct Protect {
  int n;
  Protect() : n(0) {}
  SEXP add(SEXP x) { PROTECT(x); n++; return x; }
  void release() { if(n) { UNPROTECT(n); n = 0; } }
  ~Protect() { if(n) UNPROTECT(n); }
};

struct RMatrix {
  const double* data;
  int nrow;
  int ncol;
  std::vector<int> types;
  std::vector<int> lvls;
  bool empty;

  RMatrix() : data(nullptr), nrow(0), ncol(0), empty(TRUE) {}

  RMatrix(const double* data, int nrow, int ncol, const std::vector<int>& types, const std::vector<int>& lvls) : data(data), nrow(nrow), ncol(ncol), types(types), lvls(lvls), empty(FALSE) {}

  explicit RMatrix(SEXP x_s) {
    int* d = INTEGER(Rf_getAttrib(x_s, R_DimSymbol));
    nrow = d[0];
    ncol = d[1];
    data = REAL(x_s);
    empty = FALSE;
  }

  explicit RMatrix(SEXP x_s, SEXP types_s, SEXP lvls_s) {
    int* d = INTEGER(Rf_getAttrib(x_s, R_DimSymbol));
    nrow = d[0];
    ncol = d[1];
    data = REAL(x_s);

    types.assign(INTEGER(types_s), INTEGER(types_s) + ncol);
    lvls.assign(INTEGER(lvls_s), INTEGER(lvls_s) + ncol);
    empty = FALSE;
  }

  double operator()(int i, int j) const {
    return data[i + nrow * j];
  }
};

static void finalize_data(SEXP ptr) {
  void* p = R_ExternalPtrAddr(ptr);
  if(p) {
    RMatrix* m = static_cast<RMatrix*>(p);
    delete m;
    R_ClearExternalPtr(ptr);
  }
}

extern "C" SEXP C_data_matrix(SEXP x_s, SEXP types_s, SEXP lvls_s) {
  RMatrix* mat;
  if(Rf_isNull(x_s)) mat = new RMatrix();
  else mat = new RMatrix(x_s, types_s, lvls_s);

  Protect pr;
  SEXP ptr = pr.add(R_MakeExternalPtr(mat, R_NilValue, Rf_isNull(x_s) ? R_NilValue : x_s));
  R_RegisterCFinalizerEx(ptr, finalize_data, TRUE);
  pr.release();
  return ptr;
}

struct Boost_Params {
  int M;
  int ntrees;
  int early_stopping_rounds;
  int maxdepth;
  int minbucket;
  float eta;
  float subsample;
  int max_bin;

  Boost_Params(int M, int ntrees, int early_stopping_rounds, int maxdepth, int minbucket, float eta, float subsample, int max_bin) : M(M), ntrees(ntrees), early_stopping_rounds(early_stopping_rounds), maxdepth(maxdepth), minbucket(minbucket), eta(eta), subsample(subsample), max_bin(max_bin) {}
};

static void finalize_params(SEXP ptr) {
  void* p = R_ExternalPtrAddr(ptr);
  if(p) {
    Boost_Params* q = static_cast<Boost_Params*>(p);
    delete q;
    R_ClearExternalPtr(ptr);
  }
}

extern "C" SEXP C_pgb_params(SEXP M_s, SEXP ntrees_s, SEXP early_stopping_rounds_s, SEXP maxdepth_s, SEXP minbucket_s, SEXP eta_s, SEXP subsample_s, SEXP max_bin_s) {
  Boost_Params *p = new Boost_Params(asInteger(M_s), asInteger(ntrees_s), asInteger(early_stopping_rounds_s), asInteger(maxdepth_s), asInteger(minbucket_s), (float)asReal(eta_s), (float)asReal(subsample_s), asInteger(max_bin_s));

  Protect pr;
  SEXP ptr = pr.add(R_MakeExternalPtr(p, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(ptr, finalize_params, TRUE);
  pr.release();
  return ptr;
}

struct HistFeature {
  int nbins;
  std::vector<int> row_bin;
  std::vector<float> bin_min;
  std::vector<float> bin_max;

  HistFeature() : nbins(0) {}
};

struct TrainHist {
  int nrow;
  int ncol;
  int max_bin;
  std::vector<HistFeature> cols;

  TrainHist() : nrow(0), ncol(0), max_bin(256) {}

  explicit TrainHist(const RMatrix& X, int max_bin_) : nrow(X.nrow), ncol(X.ncol), max_bin(max_bin_), cols((size_t)X.ncol) {
    if(max_bin < 2) max_bin = 2;

    std::vector<std::pair<float, int>> tmp;
    tmp.reserve((size_t)X.nrow);

    for(int j = 0; j < X.ncol; j++) {
      HistFeature& col = cols[j];

      if(X.types[j] != 0) {
        int K = X.lvls[j];
        if(K < 2) {
          col.nbins = 0;
          col.row_bin.clear();
          col.bin_min.clear();
          col.bin_max.clear();
          continue;
        }

        col.nbins = K;
        col.row_bin.assign((size_t)X.nrow, -1);

        for(int i = 0; i < X.nrow; i++) {
          double xv = X(i, j);
          if(ISNA(xv)) continue;
          int code = (int)xv;
          if(code < 1 || code > K) continue;
          col.row_bin[(size_t)i] = code - 1;
        }

        col.bin_min.clear();
        col.bin_max.clear();
        continue;
      }

      col.row_bin.assign((size_t)X.nrow, -1);

      tmp.clear();
      for(int i = 0; i < X.nrow; i++) {
        double xraw = X(i, j);
        if(ISNA(xraw)) continue;
        tmp.push_back({(float)xraw, i});
      }

      if(tmp.empty()) {
        col.nbins = 0;
        col.bin_min.clear();
        col.bin_max.clear();
        continue;
      }

      std::sort(tmp.begin(), tmp.end(), [](const std::pair<float, int>& a, const std::pair<float, int>& b) {
        if(a.first == b.first) return a.second < b.second;
        return a.first < b.first;
      });

      std::vector<float> cuts;
      cuts.reserve((size_t)max_bin > 0 ? (size_t)max_bin - 1 : 0);

      int n = (int)tmp.size();
      if(max_bin > 1) {
        for(int b = 1; b < max_bin; b++) {
          int idx = (int)std::floor((float)b * (float)n / (float)max_bin);
          if(idx <= 0 || idx >= n) continue;

          int k = idx;
          while(k < n && tmp[k].first == tmp[k - 1].first) k++;
          if(k >= n) continue;

          float cutv = tmp[k - 1].first;
          if(cuts.empty() || cutv > cuts.back()) cuts.push_back(cutv);
        }
      }

      col.nbins = (int)cuts.size() + 1;
      col.bin_min.assign((size_t)col.nbins, (float)R_PosInf);
      col.bin_max.assign((size_t)col.nbins, (float)-R_PosInf);

      int b = 0;
      for(int i = 0; i < n; i++) {
        float xv = tmp[i].first;
        int r = tmp[i].second;

        while(b < (int)cuts.size() && xv > cuts[b]) b++;

        col.row_bin[(size_t)r] = b;
        if(xv < col.bin_min[(size_t)b]) col.bin_min[(size_t)b] = xv;
        if(xv > col.bin_max[(size_t)b]) col.bin_max[(size_t)b] = xv;
      }
    }
  }
};

struct NodeHistFeature {
  int nbins;
  std::vector<int> cnt;
  std::vector<float> sum;
  std::vector<float> sum2;
  int nmiss;
  float smiss;
  float s2miss;

  NodeHistFeature() : nbins(0), nmiss(0), smiss(0.0f), s2miss(0.0f) {}
};

struct NodeHist {
  int ncol;
  std::vector<NodeHistFeature> cols;

  NodeHist() : ncol(0) {}

  explicit NodeHist(const TrainHist& H) : ncol(0) {
    init(H);
  }

  void init(const TrainHist& H) {
    ncol = H.ncol;
    cols.resize((size_t)H.ncol);
    for(int feat = 0; feat < H.ncol; feat++) {
      int B = H.cols[feat].nbins;
      NodeHistFeature& hf = cols[(size_t)feat];
      hf.nbins = B;
      hf.nmiss = 0;
      hf.smiss = 0.0f;
      hf.s2miss = 0.0f;
      if(B > 0) {
        hf.cnt.assign((size_t)B, 0);
        hf.sum.assign((size_t)B, 0.0f);
        hf.sum2.assign((size_t)B, 0.0f);
      }
      else {
        hf.cnt.clear();
        hf.sum.clear();
        hf.sum2.clear();
      }
    }
  }
};

struct TreeNode {
  int left_id;
  int right_id;
  int feature;
  float threshold;
  bool is_cat;
  int cat_levels;
  std::vector<uint64_t> left_bits;
  bool missing_left;
  float value;
  std::vector<float> gamma;

  TreeNode() : left_id(-1), right_id(-1), feature(-1), threshold(0.0f), is_cat(false), cat_levels(0), missing_left(true), value(0.0f), gamma() {}
};

struct Tree {
  std::vector<TreeNode> nodes;
};

struct Boosted_Model {
  int M;
  int d;
  std::vector<std::shared_ptr<Tree>> trees;
  float eta;
  int ntrees;
  std::vector<float> g0;

  Boosted_Model() : M(0), d(0), eta(0.0f), ntrees(0) {}
};

static void finalize_model(SEXP ptr) {
  void* p = R_ExternalPtrAddr(ptr);
  if(p) {
    Boosted_Model* m = static_cast<Boosted_Model*>(p);
    delete m;
    R_ClearExternalPtr(ptr);
  }
}

static inline float sse(float sum, float sumsq, int n) {
  if(n <= 0) return 0.0f;
  return sumsq - (sum * sum) / (float)n;
}

struct Split {
  int feature;
  float threshold;
  bool is_cat;
  int cat_levels;
  std::vector<uint64_t> left_bits;
  bool missing_left;
  float score;
  int right_first_bin;

  Split() : feature(-1), threshold(0.0f), is_cat(false), cat_levels(0), missing_left(true), score((float)R_PosInf), right_first_bin(-1) {}
};

static float quantile(const std::vector<float>& xs, float p) {
  int n = (int)xs.size();
  if(n == 0) return (float)NA_REAL;
  if(p <= 0.0f) return xs.front();
  if(p >= 1.0f) return xs.back();
  float h = (n - 1) * p + 1.0f;
  int j = (int)std::floor(h);
  float g = h - (float)j;
  if(j <= 1) return xs[0] + g * (xs[1] - xs[0]);
  if(j >= n) return xs[n - 1];
  float xj = xs[j - 1];
  float xjp1 = xs[j];
  return xj + g * (xjp1 - xj);
}

static float lower_quantile_select(std::vector<float>& x, int n, float p) {
  if(n <= 0) return (float)NA_REAL;
  if(p <= 0.0f) return *std::min_element(x.begin(), x.begin() + n);
  if(p >= 1.0f) return *std::max_element(x.begin(), x.begin() + n);

  int k = (int)std::ceil((double)p * (double)n) - 1;
  if(k < 0) k = 0;
  if(k >= n) k = n - 1;

  std::nth_element(x.begin(), x.begin() + k, x.begin() + n);
  return x[(size_t)k];
}

static void build_node_hists(const TrainHist& H, const std::vector<float>& z, const int* rows, int nrows, NodeHist& out) {
  if(out.ncol != H.ncol || (int)out.cols.size() != H.ncol) out.init(H);

  for(int feat = 0; feat < H.ncol; feat++) {
    const HistFeature& col = H.cols[(size_t)feat];
    NodeHistFeature& hf = out.cols[(size_t)feat];

    int B = col.nbins;
    hf.nbins = B;
    hf.nmiss = 0;
    hf.smiss = 0.0f;
    hf.s2miss = 0.0f;

    if(B <= 0) continue;

    std::fill(hf.cnt.begin(), hf.cnt.end(), 0);
    std::fill(hf.sum.begin(), hf.sum.end(), 0.0f);
    std::fill(hf.sum2.begin(), hf.sum2.end(), 0.0f);

    for(int idx = 0; idx < nrows; idx++) {
      int r = rows[idx];
      int bin = col.row_bin[(size_t)r];
      float zv = z[(size_t)r];

      if(bin < 0) {
        hf.nmiss++;
        hf.smiss += zv;
        hf.s2miss += zv * zv;
        continue;
      }

      hf.cnt[(size_t)bin]++;
      hf.sum[(size_t)bin] += zv;
      hf.sum2[(size_t)bin] += zv * zv;
    }
  }
}

static void subtract_inplace(const TrainHist& H, const NodeHist& parent, NodeHist& child) {
  if(child.ncol != H.ncol || (int)child.cols.size() != H.ncol) child.init(H);

  for(int feat = 0; feat < H.ncol; feat++) {
    int B = H.cols[(size_t)feat].nbins;
    NodeHistFeature& dst = child.cols[(size_t)feat];

    if(B <= 0) {
      dst.nbins = 0;
      dst.nmiss = 0;
      dst.smiss = 0.0f;
      dst.s2miss = 0.0f;
      continue;
    }

    const NodeHistFeature& p = parent.cols[(size_t)feat];

    dst.nbins = B;

    for(int b = 0; b < B; b++) {
      dst.cnt[(size_t)b] = p.cnt[(size_t)b] - dst.cnt[(size_t)b];
      dst.sum[(size_t)b] = p.sum[(size_t)b] - dst.sum[(size_t)b];
      dst.sum2[(size_t)b] = p.sum2[(size_t)b] - dst.sum2[(size_t)b];
    }

    dst.nmiss = p.nmiss - dst.nmiss;
    dst.smiss = p.smiss - dst.smiss;
    dst.s2miss = p.s2miss - dst.s2miss;
  }
}

static inline bool bits_has(const std::vector<uint64_t>& bits, int code) {
  return ((bits[(size_t)code >> 6] >> (code & 63)) & 1ULL) != 0ULL;
}

static inline void bits_set(std::vector<uint64_t>& bits, int code) {
  bits[(size_t)code >> 6] |= (1ULL << (code & 63));
}

static bool eval_continuous_split(const TrainHist& H, const NodeHist& NH, int feat, int minbucket, Split& out) {
  const HistFeature& col = H.cols[(size_t)feat];
  int B = col.nbins;
  if(B < 2) return false;

  const NodeHistFeature& hf = NH.cols[(size_t)feat];
  if(hf.nbins != B) return false;

  const std::vector<int>& cnt = hf.cnt;
  const std::vector<float>& sum = hf.sum;
  const std::vector<float>& sum2 = hf.sum2;

  int nmiss = hf.nmiss;
  float smiss = hf.smiss, s2miss = hf.s2miss;

  static thread_local std::vector<int> active_bins;
  active_bins.clear();
  active_bins.reserve((size_t)B);

  int ntot = 0;
  float stot = 0.0f, s2tot = 0.0f;
  for(int b = 0; b < B; b++) {
    int c = cnt[(size_t)b];
    if(c <= 0) continue;
    active_bins.push_back(b);
    ntot += c;
    stot += sum[(size_t)b];
    s2tot += sum2[(size_t)b];
  }

  if((int)active_bins.size() < 2 || ntot < 2) return false;

  bool found = false;

  int best_right_first_bin = -1;

  int nleft0 = 0;
  float sl = 0.0f, s2l = 0.0f;

  for(int p = 1; p < (int)active_bins.size(); p++) {
    int left_bin = active_bins[(size_t)p - 1];
    int right_bin = active_bins[(size_t)p];

    nleft0 += cnt[(size_t)left_bin];
    sl += sum[(size_t)left_bin];
    s2l += sum2[(size_t)left_bin];

    int nright0 = ntot - nleft0;
    if(nleft0 <= 0 || nright0 <= 0) continue;

    float sr = stot - sl;
    float s2r = s2tot - s2l;

    float base_score = sse(sl, s2l, nleft0) + sse(sr, s2r, nright0);

    float score = (float)R_PosInf;
    bool miss_left = true;

    if(nmiss == 0) {
      if(nleft0 < minbucket || nright0 < minbucket) continue;
      score = base_score;
      miss_left = true;
    }
    else {
      bool ok_left = (nleft0 + nmiss >= minbucket) && (nright0 >= minbucket);
      bool ok_right = (nleft0 >= minbucket) && (nright0 + nmiss >= minbucket);

      float score_left = (float)R_PosInf;
      float score_right = (float)R_PosInf;

      if(ok_left) score_left = sse(sl + smiss, s2l + s2miss, nleft0 + nmiss) + sse(sr, s2r, nright0);
      if(ok_right) score_right = sse(sl, s2l, nleft0) + sse(sr + smiss, s2r + s2miss, nright0 + nmiss);

      if(!ok_left && !ok_right) continue;

      if(score_left <= score_right) {
        score = score_left;
        miss_left = true;
      }
      else {
        score = score_right;
        miss_left = false;
      }
    }

    if(score < out.score) {
      best_right_first_bin = right_bin;

      out.feature = feat;
      out.threshold = 0.5f * (col.bin_max[(size_t)left_bin] + col.bin_min[(size_t)right_bin]);
      out.is_cat = false;
      out.cat_levels = 0;
      out.left_bits.clear();
      out.missing_left = miss_left;
      out.score = score;
      out.right_first_bin = best_right_first_bin;
      found = true;
    }
  }

  return found;
}

static bool eval_categorical_split(const NodeHist& NH, int feat, int minbucket, Split& out) {
  const NodeHistFeature& hf = NH.cols[(size_t)feat];
  int K = hf.nbins;
  if(K < 2) return false;

  const std::vector<int>& cnt = hf.cnt;
  const std::vector<float>& sum = hf.sum;
  const std::vector<float>& sum2 = hf.sum2;

  int nmiss = hf.nmiss;
  float smiss = hf.smiss;
  float s2miss = hf.s2miss;

  int ntot = 0;
  float stot = 0.0f;
  float s2tot = 0.0f;
  for(int k = 0; k < K; k++) {
    int c = cnt[(size_t)k];
    if(c <= 0) continue;
    ntot += c;
    stot += sum[(size_t)k];
    s2tot += sum2[(size_t)k];
  }
  if(ntot < 2) return false;

  static thread_local std::vector<int> ord;
  static thread_local std::vector<int> pc;
  static thread_local std::vector<float> ps;
  static thread_local std::vector<float> ps2;

  ord.clear();
  ord.reserve((size_t)K);
  for(int k = 0; k < K; k++) if(cnt[(size_t)k] > 0) ord.push_back(k);

  int P = (int)ord.size();
  if(P < 2) return false;

  std::sort(ord.begin(), ord.end(), [&](int a, int b) {
    float ma = sum[(size_t)a] / (float)cnt[(size_t)a];
    float mb = sum[(size_t)b] / (float)cnt[(size_t)b];
    if(ma == mb) return a < b;
    return ma < mb;
  });

  pc.resize((size_t)P);
  ps.resize((size_t)P);
  ps2.resize((size_t)P);

  int cacc = 0;
  float sacc = 0.0f;
  float s2acc = 0.0f;
  for(int i = 0; i < P; i++) {
    int lv = ord[(size_t)i];
    cacc += cnt[(size_t)lv];
    sacc += sum[(size_t)lv];
    s2acc += sum2[(size_t)lv];
    pc[(size_t)i] = cacc;
    ps[(size_t)i] = sacc;
    ps2[(size_t)i] = s2acc;
  }

  bool found = false;

  int best_cut = -1;
  bool best_miss_left = true;
  float best_score = out.score;

  for(int cut = 1; cut <= P - 1; cut++) {
    int nleft0 = pc[(size_t)cut - 1];
    int nright0 = ntot - nleft0;
    if(nleft0 <= 0 || nright0 <= 0) continue;

    float sl = ps[(size_t)cut - 1];
    float s2l = ps2[(size_t)cut - 1];
    float sr = stot - sl;
    float s2r = s2tot - s2l;

    float base_score = sse(sl, s2l, nleft0) + sse(sr, s2r, nright0);

    float score = (float)R_PosInf;
    bool miss_left = true;

    if(nmiss == 0) {
      if(nleft0 < minbucket || nright0 < minbucket) continue;
      score = base_score;
      miss_left = true;
    }
    else {
      bool ok_left = (nleft0 + nmiss >= minbucket) && (nright0 >= minbucket);
      bool ok_right = (nleft0 >= minbucket) && (nright0 + nmiss >= minbucket);

      float score_left = (float)R_PosInf;
      float score_right = (float)R_PosInf;

      if(ok_left) score_left = sse(sl + smiss, s2l + s2miss, nleft0 + nmiss) + sse(sr, s2r, nright0);
      if(ok_right) score_right = sse(sl, s2l, nleft0) + sse(sr + smiss, s2r + s2miss, nright0 + nmiss);

      if(!ok_left && !ok_right) continue;

      if(score_left <= score_right) {
        score = score_left;
        miss_left = true;
      }
      else {
        score = score_right;
        miss_left = false;
      }
    }

    if(score < best_score) {
      best_score = score;
      best_cut = cut;
      best_miss_left = miss_left;
      found = true;
    }
  }

  if(!found) return false;

  out.feature = feat;
  out.threshold = 0.0f;
  out.is_cat = true;
  out.cat_levels = K;
  out.missing_left = best_miss_left;
  out.score = best_score;
  out.right_first_bin = -1;

  int nwords = ((K + 1) + 63) >> 6;
  out.left_bits.assign((size_t)nwords, 0ULL);

  for(int i = 0; i < best_cut; i++) {
    int code = ord[(size_t)i] + 1;
    if(code >= 1 && code <= K) bits_set(out.left_bits, code);
  }

  return true;
}

static bool find_best_split(const RMatrix& X, const TrainHist& H, const NodeHist& NH, int minbucket, Split& out) {
  out = Split();
  bool found = false;

  static thread_local std::vector<int> feat_order;
  feat_order.resize((size_t)X.ncol);
  for(int j = 0; j < X.ncol; j++) feat_order[(size_t)j] = j;
  for(int j = X.ncol - 1; j >= 1; j--) {
    int jj = (int)std::floor(unif_rand() * (double)(j + 1));
    if(jj < 0) jj = 0;
    if(jj > j) jj = j;
    std::swap(feat_order[(size_t)j], feat_order[(size_t)jj]);
  }

  for(int j = 0; j < X.ncol; j++) {
    int feat = feat_order[(size_t)j];

    Split cand;
    bool ok;

    if(X.types[(size_t)feat] == 0) ok = eval_continuous_split(H, NH, feat, minbucket, cand);
    else ok = eval_categorical_split(NH, feat, minbucket, cand);

    if(ok && cand.score < out.score) {
      out = std::move(cand);
      found = true;
    }
  }

  return found;
}

static int part_rows_num(const HistFeature& col, int* rows, int nrows, int right_first_bin, bool missing_left) {
  int i = 0;
  int nm = nrows - 1;

  while(i <= nm) {
    int r = rows[i];
    int bin = col.row_bin[(size_t)r];

    bool go_left;
    if(bin < 0) go_left = missing_left;
    else go_left = (bin < right_first_bin);

    if(go_left) i++;
    else {
      std::swap(rows[i], rows[nm]);
      nm--;
    }
  }

  return i;
}

static int part_rows_cat(const HistFeature& col, int* rows, int nrows, const std::vector<uint64_t>& left_bits, int K, bool missing_left) {
  int i = 0;
  int nm = nrows - 1;

  while(i <= nm) {
    int r = rows[i];
    int bin = col.row_bin[(size_t)r];

    bool go_left;
    if(bin < 0) go_left = missing_left;
    else {
      int code = bin + 1;
      if(code < 1 || code > K) go_left = missing_left;
      else go_left = bits_has(left_bits, code);
    }

    if(go_left) i++;
    else {
      std::swap(rows[i], rows[nm]);
      nm--;
    }
  }

  return i;
}

static bool node_stats_from_hist(const NodeHist& NH, float& sum, int& n) {
  int d = NH.ncol;
  for(int feat = 0; feat < d; feat++) {
    const NodeHistFeature& hf = NH.cols[(size_t)feat];
    int B = hf.nbins;
    if(B <= 0) continue;

    float s = hf.smiss;
    int nn = hf.nmiss;

    for(int b = 0; b < B; b++) {
      nn += hf.cnt[(size_t)b];
      s += hf.sum[(size_t)b];
    }

    sum = s;
    n = nn;
    return true;
  }

  return false;
}

static int build_tree_rec(Tree& tree, const RMatrix& X, const TrainHist& H, const std::vector<float>& z, int* rows, int nrows, const NodeHist& current_hist, std::vector<NodeHist>& hist_pool, int current_depth, int maxdepth, int minbucket) {
  TreeNode node;

  float sum = 0.0f;
  int n0 = nrows;

  int nh_n = 0;
  float nh_sum = 0.0f;
  if(node_stats_from_hist(current_hist, nh_sum, nh_n) && nh_n == n0) {
    sum = nh_sum;
  }
  else {
    for(int idx = 0; idx < nrows; idx++) {
      float v = z[(size_t)rows[idx]];
      sum += v;
    }
  }

  node.value = sum / (float)n0;

  int id = (int)tree.nodes.size();
  tree.nodes.push_back(node);

  if(current_depth >= maxdepth) return id;
  if(nrows < 2 * minbucket) return id;

  Split sp;
  if(!find_best_split(X, H, current_hist, minbucket, sp)) return id;

  int left_count = 0;

  if(!sp.is_cat) {
    const HistFeature& col = H.cols[(size_t)sp.feature];
    left_count = part_rows_num(col, rows, nrows, sp.right_first_bin, sp.missing_left);
  }
  else {
    const HistFeature& col = H.cols[(size_t)sp.feature];
    left_count = part_rows_cat(col, rows, nrows, sp.left_bits, sp.cat_levels, sp.missing_left);
  }

  int right_count = nrows - left_count;
  if(left_count <= 0 || right_count <= 0) return id;

  tree.nodes[(size_t)id].feature = sp.feature;
  tree.nodes[(size_t)id].threshold = sp.threshold;
  tree.nodes[(size_t)id].is_cat = sp.is_cat;
  tree.nodes[(size_t)id].cat_levels = sp.cat_levels;
  tree.nodes[(size_t)id].left_bits = std::move(sp.left_bits);
  tree.nodes[(size_t)id].missing_left = sp.missing_left;

  if(current_depth + 1 > maxdepth) return id;

  NodeHist& child_hist = hist_pool[(size_t)current_depth + 1];

  if(left_count <= right_count) {
    build_node_hists(H, z, rows, left_count, child_hist);
    int left_id = build_tree_rec(tree, X, H, z, rows, left_count, child_hist, hist_pool, current_depth + 1, maxdepth, minbucket);
    subtract_inplace(H, current_hist, child_hist);
    int right_id = build_tree_rec(tree, X, H, z, rows + left_count, right_count, child_hist, hist_pool, current_depth + 1, maxdepth, minbucket);
    tree.nodes[(size_t)id].left_id = left_id;
    tree.nodes[(size_t)id].right_id = right_id;
  }
  else {
    build_node_hists(H, z, rows + left_count, right_count, child_hist);
    int right_id = build_tree_rec(tree, X, H, z, rows + left_count, right_count, child_hist, hist_pool, current_depth + 1, maxdepth, minbucket);
    subtract_inplace(H, current_hist, child_hist);
    int left_id = build_tree_rec(tree, X, H, z, rows, left_count, child_hist, hist_pool, current_depth + 1, maxdepth, minbucket);
    tree.nodes[(size_t)id].left_id = left_id;
    tree.nodes[(size_t)id].right_id = right_id;
  }

  return id;
}

static std::shared_ptr<Tree> fit_tree(const RMatrix& X, const TrainHist& H, const std::vector<float>& z, const std::vector<int>& inbag, int maxdepth, int minbucket) {
  std::shared_ptr<Tree> tr = std::make_shared<Tree>();

  std::vector<int> rows = inbag;

  std::vector<NodeHist> hist_pool;
  hist_pool.reserve((size_t)maxdepth + 2);
  for(int d = 0; d <= maxdepth + 1; d++) hist_pool.emplace_back(H);

  build_node_hists(H, z, rows.data(), (int)rows.size(), hist_pool[0]);
  build_tree_rec(*tr, X, H, z, rows.data(), (int)rows.size(), hist_pool[0], hist_pool, 0, maxdepth, minbucket);

  return tr;
}

static inline int leaf_id_one(const Tree& tr, const RMatrix& X, int row) {
  int id = 0;
  while(true) {
    const TreeNode& nd = tr.nodes[(size_t)id];
    if(nd.feature < 0 || nd.left_id < 0 || nd.right_id < 0) return id;

    double xv = X(row, nd.feature);
    bool go_left;

    if(ISNA(xv)) go_left = nd.missing_left;
    else if(!nd.is_cat) go_left = (float)xv <= nd.threshold;
    else {
      int code = (int)xv;
      if(code < 1 || code > nd.cat_levels) go_left = nd.missing_left;
      else go_left = bits_has(nd.left_bits, code);
    }

    id = go_left ? nd.left_id : nd.right_id;
  }
}

static void loss_quantile(const std::vector<float>& y, const std::vector<float>& preds, const std::vector<float>& targets, std::vector<float>& out) {
  int n = (int)y.size();
  int M = (int)targets.size();

  out.resize((size_t)M);

  for(int m = 0; m < M; m++) {
    float tau = targets[(size_t)m];
    float acc = 0.0f;
    const float* pm = preds.data() + (size_t)n * (size_t)m;
    for(int i = 0; i < n; i++) {
      float e = y[(size_t)i] - pm[(size_t)i];
      acc += e * (tau - ((e < 0.0f) ? 1.0f : 0.0f));
    }
    out[(size_t)m] = acc / (float)n;
  }
}

static void pava_project(const float* x, int n, float* out) {
  std::vector<float> level((size_t)n);
  std::vector<int> count((size_t)n);

  int nb = 0;
  for(int i = 0; i < n; i++) {
    level[(size_t)nb] = x[i];
    count[(size_t)nb] = 1;
    nb++;

    while(nb >= 2 && level[(size_t)nb - 2] > level[(size_t)nb - 1]) {
      float s = level[(size_t)nb - 2] * (float)count[(size_t)nb - 2] + level[(size_t)nb - 1] * (float)count[(size_t)nb - 1];
      int c = count[(size_t)nb - 2] + count[(size_t)nb - 1];
      level[(size_t)nb - 2] = s / (float)c;
      count[(size_t)nb - 2] = c;
      nb--;
    }
  }

  int pos = 0;
  for(int b = 0; b < nb; b++) {
    for(int j = 0; j < count[(size_t)b]; j++) {
      out[(size_t)pos] = level[(size_t)b];
      pos++;
    }
  }
}

static void project_quantiles(const std::vector<float>& in, int n, int M, std::vector<float>& out) {
  out.resize((size_t)n * (size_t)M);

  std::vector<float> row((size_t)M);
  std::vector<float> proj((size_t)M);

  for(int i = 0; i < n; i++) {
    for(int m = 0; m < M; m++) row[(size_t)m] = in[(size_t)i + (size_t)n * (size_t)m];
    pava_project(row.data(), M, proj.data());
    for(int m = 0; m < M; m++) out[(size_t)i + (size_t)n * (size_t)m] = proj[(size_t)m];
  }
}

static inline float plaplace_cdf(float x) {
  float e = 0.5 * std::exp(-std::fabs(x));
  return (x >= 0.0) ? (1.0 - e) : e;
}

static float ldqg(const std::vector<float>& targets, const std::vector<float>& preds, const std::vector<float>& y, int n, float h) {
  int M = (int)targets.size();

  float inv_h = 1.0 / h;

  float out = 0.0;

  for(int i = 0; i < n; i++) {
    float dens = 0.0;
    float yy = (float)y[(size_t)i];

    for(int m = 0; m < M - 1; m++) {
      float w = (float)targets[(size_t)m + 1] - (float)targets[(size_t)m];
      float ql = (float)preds[(size_t)i + (size_t)n * (size_t)m];
      float qr = (float)preds[(size_t)i + (size_t)n * (size_t)(m + 1)];
      float dq = qr - ql;

      if(dq > 0.0) dens += (w / dq) * (plaplace_cdf((yy - ql) * inv_h) - plaplace_cdf((yy - qr) * inv_h));
      else if(dq == 0.0) dens += w * 0.5 * std::exp(-std::fabs((yy - ql) * inv_h)) * inv_h;
      else dens += (w / (-dq)) * (plaplace_cdf((yy - qr) * inv_h) - plaplace_cdf((yy - ql) * inv_h));
    }

    dens /= ((float)targets[(size_t)M - 1] - (float)targets[0]);
    out += std::log(dens);
  }

  return out;
}

template <class F>
static float maximize_golden(F f, float a, float b, float& xbest, float tol = 1e-2) {
  const float gr = 0.5 * (std::sqrt(5.0) - 1.0);

  float c = b - gr * (b - a);
  float d = a + gr * (b - a);
  float fc = f(c);
  float fd = f(d);

  while(std::fabs(b - a) > tol * (1.0 + std::fabs(c) + std::fabs(d))) {
    if(fc < fd) {
      a = c;
      c = d;
      fc = fd;
      d = a + gr * (b - a);
      fd = f(d);
    }
    else {
      b = d;
      d = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = f(c);
    }
  }

  if(fc >= fd) {
    xbest = c;
    return fc;
  }

  xbest = d;
  return fd;
}

template <class F>
static float maximize_grid(F f, float x0, float& xbest, float step = 1e-2) {
  float f0 = f(x0);
  float fl = f(x0 - step);
  float fr = f(x0 + step);

  if(f0 >= fl && f0 >= fr) {
    xbest = x0;
    return f0;
  }

  if(fr >= fl && fr > f0) {
    float x = x0 + step;
    float fx = fr;
    while(true) {
      float xn = x + step;
      float fn = f(xn);
      if(fn <= fx) break;
      x = xn;
      fx = fn;
    }
    xbest = x;
    return fx;
  }

  float x = x0 - step;
  float fx = fl;
  while(true) {
    float xn = x - step;
    float fn = f(xn);
    if(fn <= fx) break;
    x = xn;
    fx = fn;
  }
  xbest = x;
  return fx;
}

struct Boosting_Model {
  std::vector<std::shared_ptr<Tree>> trees;
  std::vector<float> g0;
  std::vector<float> targets;
  RMatrix* X_train;
  TrainHist X_train_hist;
  RMatrix* X_valid;
  int ntrain;
  int nvalid;
  std::vector<float> y_train;
  std::vector<float> y_valid;
  std::vector<float> curr_train;
  std::vector<float> curr_valid;
  std::vector<float> loss_mat;
  std::vector<float> loss_vec;
  Boost_Params* params;

  int count_oob;
  int t;
  std::vector<int> perm;
  std::vector<int> inbag;

  std::vector<float> z;
  std::vector<float> pred_train;
  std::vector<int> leaf_id_train;

  std::vector<float> pred_valid;
  std::vector<int> leaf_id_valid;

  std::vector<float> y_inbag;
  std::vector<float> curr_inbag;

  std::vector<float> lv;

  std::vector<int> nz_buf;
  std::vector<float> w_buf;
  std::vector<float> h_buf;
  std::vector<int> sgn_buf;
  std::vector<float> u_buf;
  std::vector<float> wk_buf;
  std::vector<int> sk_buf;
  std::vector<int> ord_buf;

  std::vector<float> y_leaf_buf;
  std::vector<float> add_leaf_buf;
  std::vector<float> curr_leaf_buf;
  std::vector<float> gamma_leaf_buf;

  int best_t = -1;
  float best_loss = (float)R_PosInf;
  bool should_stop = FALSE;

  Boosting_Model(RMatrix* X_train, RMatrix* X_valid, std::vector<float> &y_train, std::vector<float> &y_valid, Boost_Params* params) : X_train(X_train), X_valid(X_valid), y_train(y_train), y_valid(y_valid), params(params) {
    t = 0;
    ntrain = X_train->nrow;
    nvalid = !X_valid->empty ? X_valid->nrow : 0;

    X_train_hist = TrainHist(*X_train, params->max_bin);

    g0.resize((size_t)params->M);
    targets.resize((size_t)params->M);
    curr_train.resize((size_t)ntrain * (size_t)params->M);
    curr_valid.resize((size_t)nvalid * (size_t)params->M);
    std::vector<float> ys = y_train;
    std::sort(ys.begin(), ys.end());

    for(int m = 0; m < params->M; m++) {
      targets[(size_t)m] = (float)(m + 1) / (float)(params->M + 1);
      g0[(size_t)m] = quantile(ys, targets[(size_t)m]);
      for(int i = 0; i < ntrain; i++) curr_train[(size_t)i + (size_t)ntrain * (size_t)m] = g0[(size_t)m];
      for(int i = 0; i < nvalid; i++) curr_valid[(size_t)i + (size_t)nvalid * (size_t)m] = g0[(size_t)m];
    }

    loss_mat.resize((size_t)params->M * (size_t)params->ntrees, (float)NA_REAL);
    loss_vec.resize((size_t)params->ntrees, (float)NA_REAL);

    count_oob = (int)std::round((1.0 - params->subsample) * (float)ntrain);

    trees.reserve((size_t)params->ntrees);

    perm.resize((size_t)ntrain);
    inbag.reserve((size_t)ntrain);

    z.resize((size_t)ntrain, 0.0f);
    pred_train.resize((size_t)ntrain);
    leaf_id_train.resize((size_t)ntrain);

    if(!X_valid->empty) {
      pred_valid.resize((size_t)nvalid);
      leaf_id_valid.resize((size_t)nvalid);
    }

    y_inbag.resize((size_t)ntrain);
    curr_inbag.resize((size_t)ntrain * (size_t)params->M);

    lv.resize((size_t)params->M, 0.0f);

    gamma_leaf_buf.resize((size_t)params->M, 0.0f);
  }

  void add_one() {
    inbag.clear();

    for(int i = 0; i < ntrain; i++) perm[(size_t)i] = i;
    for(int i = ntrain - 1; i >= 1; i--) {
      int ii = (int)std::floor(unif_rand() * (float)(i + 1));
      if(ii < 0) ii = 0;
      if(ii > i) ii = i;
      std::swap(perm[(size_t)i], perm[(size_t)ii]);
    }

    if(count_oob == 0) inbag = perm;
    else {
      for(int i = count_oob; i < ntrain; i++) inbag.push_back(perm[(size_t)i]);
    }
    if(inbag.empty()) Rf_error("Not enough inbag data.");

    int chosen = (int)std::floor(unif_rand() * (float)params->M);
    if(chosen >= params->M) chosen = params->M - 1; //évènement de probabilité nulle mais numériquement possible

    std::fill(z.begin(), z.end(), 0.0f);

    float tau = targets[(size_t)chosen];
    const float* curm = curr_train.data() + (size_t)ntrain * (size_t)chosen;
    for(int i = 0; i < (int)inbag.size(); i++) {
      int r = inbag[(size_t)i];
      float D = y_train[(size_t)r] - curm[(size_t)r];
      float grad = tau - ((D < 0.0f) ? 1.0f : 0.0f);
      z[(size_t)r] = -grad;
    }

    std::shared_ptr<Tree> tr = fit_tree(*X_train, X_train_hist, z, inbag, params->maxdepth, params->minbucket);
    trees.push_back(tr);

    int ninbag = (int)inbag.size();
    if((int)y_inbag.size() < ninbag) y_inbag.resize((size_t)ninbag);
    if((int)curr_inbag.size() < ninbag * params->M) curr_inbag.resize((size_t)ninbag * (size_t)params->M);

    for(size_t k = 0; k < tr->nodes.size(); k++) tr->nodes[k].gamma.clear();

    std::vector<std::vector<int>> leaf_to_pos((size_t)tr->nodes.size());

    for(int i = 0; i < ninbag; i++) {
      int r = inbag[(size_t)i];
      int lid = leaf_id_one(*tr, *X_train, r);
      y_inbag[(size_t)i] = y_train[(size_t)r];
      for(int m = 0; m < params->M; m++) curr_inbag[(size_t)i + (size_t)ninbag * (size_t)m] = curr_train[(size_t)r + (size_t)ntrain * (size_t)m];
      leaf_to_pos[(size_t)lid].push_back(i);
    }

    std::vector<int> leaf_quota((size_t)tr->nodes.size(), 0);
    std::vector<std::pair<float, int>> leaf_frac;
    leaf_frac.reserve(tr->nodes.size());

    int linear_n = ninbag;
    if(params->max_bin > 0 && linear_n > params->max_bin) linear_n = params->max_bin;

    int allocated = 0;

    for(size_t qlid = 0; qlid < tr->nodes.size(); qlid++) {
      int Lq = (int)leaf_to_pos[qlid].size();
      if(Lq <= 0) continue;

      float exact = (float)linear_n * (float)Lq / (float)ninbag;
      int q0 = (int)std::floor(exact);
      int q = q0;

      if(q < 1) q = 1;
      if(q > Lq) q = Lq;

      leaf_quota[qlid] = q;
      allocated += q;

      float frac = exact - (float)q0;
      if(q < Lq) leaf_frac.push_back({frac, (int)qlid});
    }

    if(allocated < linear_n) {
      std::sort(leaf_frac.begin(), leaf_frac.end(), [](const std::pair<float, int>& a, const std::pair<float, int>& b) {
        if(a.first == b.first) return a.second < b.second;
        return a.first > b.first;
      });

      int rem = linear_n - allocated;
      for(int i = 0; i < rem && i < (int)leaf_frac.size(); i++) {
        int qlid = leaf_frac[(size_t)i].second;
        leaf_quota[(size_t)qlid]++;
      }
    }

    for(size_t lid = 0; lid < tr->nodes.size(); lid++) { // recherche linéaire
      TreeNode& nd = tr->nodes[lid];
      if(nd.feature >= 0 && nd.left_id >= 0 && nd.right_id >= 0) continue;
      const std::vector<int>& pos = leaf_to_pos[lid];
      int L = (int)pos.size();
      if(L <= 0) continue;

      float a0 = nd.value;
      nd.gamma.assign((size_t)params->M, 0.0f);

      if(a0 == 0.0f || ISNA((double)a0)) continue;

      int S = leaf_quota[lid];
      if(S <= 0) continue;

      nz_buf.resize((size_t)L);
      for(int i = 0; i < L; i++) nz_buf[(size_t)i] = i;

      if(S < L) {
        for(int i = 0; i < S; i++) {
          int ii = i + (int)std::floor(unif_rand() * (float)(L - i));
          if(ii < i) ii = i;
          if(ii >= L) ii = L - 1;
          std::swap(nz_buf[(size_t)i], nz_buf[(size_t)ii]);
        }
      }

      u_buf.resize((size_t)S);

      for(int m = 0; m < params->M; m++) {
        int Q = 0;

        for(int i = 0; i < S; i++) {
          int ii = pos[(size_t)nz_buf[(size_t)i]];
          float r = y_inbag[(size_t)ii] - curr_inbag[(size_t)ii + (size_t)ninbag * (size_t)m];
          float ui = r / a0;

          if(std::isfinite((double)ui)) {
            u_buf[(size_t)Q] = ui;
            Q++;
          }
        }

        if(Q <= 0) {
          nd.gamma[(size_t)m] = 0.0f;
          continue;
        }

        float p = a0 > 0.0f ? targets[(size_t)m] : 1.0f - targets[(size_t)m];
        nd.gamma[(size_t)m] = lower_quantile_select(u_buf, Q, p);
      }
    }

    for(int i = 0; i < ntrain; i++) {
      int lid = leaf_id_one(*tr, *X_train, i);
      leaf_id_train[(size_t)i] = lid;
      pred_train[(size_t)i] = tr->nodes[(size_t)lid].value;
    }

    for(int m = 0; m < params->M; m++) {
      float* cur = curr_train.data() + (size_t)ntrain * (size_t)m;
      for(int i = 0; i < ntrain; i++) {
        int lid = leaf_id_train[(size_t)i];
        const TreeNode& nd = tr->nodes[(size_t)lid];
        if((int)nd.gamma.size() == params->M) cur[(size_t)i] += pred_train[(size_t)i] * nd.gamma[(size_t)m] * params->eta;
      }
    }

    if(!X_valid->empty) {
      for(int i = 0; i < nvalid; i++) {
        int lid = leaf_id_one(*tr, *X_valid, i);
        leaf_id_valid[(size_t)i] = lid;
        pred_valid[(size_t)i] = tr->nodes[(size_t)lid].value;
      }

      for(int m = 0; m < params->M; m++) {
        float* cur = curr_valid.data() + (size_t)nvalid * (size_t)m;
        for(int i = 0; i < nvalid; i++) {
          int lid = leaf_id_valid[(size_t)i];
          const TreeNode& nd = tr->nodes[(size_t)lid];
          if((int)nd.gamma.size() == params->M) cur[(size_t)i] += pred_valid[(size_t)i] * nd.gamma[(size_t)m] * params->eta;
        }
      }

      loss_quantile(y_valid, curr_valid, targets, lv);
      loss_vec[(size_t)t] = 0.0f;

      for(int m = 0; m < params->M; m++) {
        loss_mat[(size_t)m + (size_t)params->M * (size_t)t] = lv[(size_t)m];
        loss_vec[(size_t)t] += lv[(size_t)m];
      }

      if(best_t < 0 || loss_vec[(size_t)t] < best_loss) {
        best_loss = loss_vec[(size_t)t];
        best_t = t;
      }
      if(t - best_t >= params->early_stopping_rounds) should_stop = TRUE;
    }
    else {
      loss_quantile(y_train, curr_train, targets, lv);
      loss_vec[(size_t)t] = 0.0f;

      for(int m = 0; m < params->M; m++) {
        loss_mat[(size_t)m + (size_t)params->M * (size_t)t] = lv[(size_t)m];
        loss_vec[(size_t)t] += lv[(size_t)m];
      }
    }
    t++;
  }

  Boosted_Model* get_trained() const {
    int best_t_out = best_t;
    if(X_valid->empty) best_t_out = t - 1;
    std::vector<std::shared_ptr<Tree>> trees_out((size_t)(best_t_out + 1));
    for(int tt = 0; tt < best_t_out + 1; tt++) trees_out[(size_t)tt] = trees[(size_t)tt];

    Boosted_Model* model = new Boosted_Model();
    model->M = params->M;
    model->d = X_train->ncol;
    model->eta = params->eta;
    model->trees = trees_out;
    model->ntrees = best_t_out + 1;
    model->g0 = g0;

    return model;
  }
};

extern "C" SEXP C_pgb_fit(SEXP X_train_s, SEXP X_valid_s, SEXP y_train_s, SEXP y_valid_s, SEXP params_s) {
  void* X_train_p = R_ExternalPtrAddr(X_train_s);
  void* X_valid_p = R_ExternalPtrAddr(X_valid_s);
  void* params_p = R_ExternalPtrAddr(params_s);
  RMatrix* X_train = static_cast<RMatrix*>(X_train_p);
  RMatrix* X_valid = static_cast<RMatrix*>(X_valid_p);
  Boost_Params* params = static_cast<Boost_Params*>(params_p);

  int ntrain = X_train->nrow;
  int nvalid = !X_valid->empty ? X_valid->nrow : 0;

  std::vector<float> y_train((size_t)ntrain);
  std::vector<float> y_valid((size_t)nvalid);

  const double* yt = REAL(y_train_s);

  for(int i = 0; i < ntrain; i++) y_train[(size_t)i] = (float)yt[(size_t)i];
  if(!X_valid->empty) {
    const double* yv = REAL(y_valid_s);
    for(int i = 0; i < nvalid; i++) y_valid[(size_t)i] = (float)yv[(size_t)i];
  }

  Boosting_Model* model = new Boosting_Model(X_train, X_valid, y_train, y_valid, params);

  GetRNGstate();

  for(int t = 0; t < params->ntrees; t++) {
    model->add_one();
    if(model->should_stop) break;
  }

  PutRNGstate();

  Boosted_Model* model_out = model->get_trained();
  Protect pr;

  SEXP model_ptr = pr.add(R_MakeExternalPtr(model_out, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(model_ptr, finalize_model, TRUE);

  SEXP loss_out = pr.add(allocMatrix(REALSXP, params->M, model_out->ntrees));
  for(int t = 0; t < model_out->ntrees; t++) {
    for(int m = 0; m < params->M; m++) REAL(loss_out)[m + params->M * t] = (double)model->loss_mat[(size_t)m + (size_t)params->M * (size_t)t];
  }

  SEXP targets_out = pr.add(allocVector(REALSXP, params->M));
  for(int m = 0; m < params->M; m++) REAL(targets_out)[m] = (double)model->targets[(size_t)m];

  SEXP out = pr.add(allocVector(VECSXP, 3));
  SEXP names = pr.add(allocVector(STRSXP, 3));
  SET_STRING_ELT(names, 0, mkChar("loss"));
  SET_STRING_ELT(names, 1, mkChar("model_ptr"));
  SET_STRING_ELT(names, 2, mkChar("targets"));
  setAttrib(out, R_NamesSymbol, names);

  SET_VECTOR_ELT(out, 0, loss_out);
  SET_VECTOR_ELT(out, 1, model_ptr);
  SET_VECTOR_ELT(out, 2, targets_out);

  pr.release();
  delete model;

  return out;
}

extern "C" SEXP C_pgb_best_iter(SEXP X_s, SEXP y_s, SEXP fold_id_s, SEXP params_s, SEXP select_h_code_s, SEXP lower_s, SEXP upper_s) {
  void* X_p = R_ExternalPtrAddr(X_s);
  void* params_p = R_ExternalPtrAddr(params_s);
  int select_h_code = asInteger(select_h_code_s);
  bool select_h = select_h_code > 1;
  bool greedy_h = select_h_code == 3;

  RMatrix* X = static_cast<RMatrix*>(X_p);
  Boost_Params* params = static_cast<Boost_Params*>(params_p);

  std::vector<float> y((size_t)X->nrow);

  const double* yt = REAL(y_s);
  for(int i = 0; i < X->nrow; i++) y[(size_t)i] = (float)yt[(size_t)i];

  std::vector<int> fold_id((size_t)X->nrow);

  const int* folds = INTEGER(fold_id_s);
  int K = folds[0];
  for(int i = 0; i < X->nrow; i++) {
    if(folds[i] > K) K = folds[i];
  }
  for(int i = 0; i < X->nrow; i++) fold_id[(size_t)i] = folds[i] - 1;

  std::vector<std::unique_ptr<RMatrix>> X_train_fold((size_t)K);
  std::vector<std::unique_ptr<RMatrix>> X_valid_fold((size_t)K);
  std::vector<std::vector<float>> y_train_fold((size_t)K);
  std::vector<std::vector<float>> y_valid_fold((size_t)K);
  std::vector<std::unique_ptr<Boosting_Model>> models((size_t)K);
  std::vector<std::vector<float>> proj_valid_fold;
  if(select_h) proj_valid_fold.resize((size_t)K);
  std::vector<std::vector<float>> best_valid_fold;
  if(select_h && greedy_h) best_valid_fold.resize((size_t)K);

  int best_t = -1;
  float best_loss = R_PosInf;
  float best_obj = R_NegInf;
  float best_h = 0.0;

  float h_lower = (float)Rf_asReal(lower_s);
  float h_upper = (float)Rf_asReal(upper_s);
  float step = (h_upper - h_lower) / 100;

  for(int k = 0; k < K; k++) {
    std::vector<int> train_rows;
    std::vector<int> valid_rows;
    train_rows.reserve((size_t)X->nrow);
    valid_rows.reserve((size_t)X->nrow);

    for(int i = 0; i < X->nrow; i++) {
      if(fold_id[(size_t)i] == k) valid_rows.push_back(i);
      else train_rows.push_back(i);
    }

    int ntrain = (int)train_rows.size();
    int nvalid = (int)valid_rows.size();

    double* xtr = (double*)R_alloc((size_t)ntrain * (size_t)X->ncol, sizeof(double));
    double* xva = (double*)R_alloc((size_t)nvalid * (size_t)X->ncol, sizeof(double));

    for(int j = 0; j < X->ncol; j++) {
      const double* col = X->data + (size_t)X->nrow * (size_t)j;
      double* col_tr = xtr + (size_t)ntrain * (size_t)j;
      double* col_va = xva + (size_t)nvalid * (size_t)j;

      for(int ii = 0; ii < ntrain; ii++) col_tr[(size_t)ii] = col[(size_t)train_rows[(size_t)ii]];
      for(int ii = 0; ii < nvalid; ii++) col_va[(size_t)ii] = col[(size_t)valid_rows[(size_t)ii]];
    }

    y_train_fold[(size_t)k].resize((size_t)ntrain);
    y_valid_fold[(size_t)k].resize((size_t)nvalid);

    for(int ii = 0; ii < ntrain; ii++) y_train_fold[(size_t)k][(size_t)ii] = y[(size_t)train_rows[(size_t)ii]];
    for(int ii = 0; ii < nvalid; ii++) y_valid_fold[(size_t)k][(size_t)ii] = y[(size_t)valid_rows[(size_t)ii]];

    X_train_fold[(size_t)k].reset(new RMatrix(xtr, ntrain, X->ncol, X->types, X->lvls));
    X_valid_fold[(size_t)k].reset(new RMatrix(xva, nvalid, X->ncol, X->types, X->lvls));

    models[(size_t)k].reset(new Boosting_Model(
        X_train_fold[(size_t)k].get(),
        X_valid_fold[(size_t)k].get(),
        y_train_fold[(size_t)k],
        y_valid_fold[(size_t)k],
        params
    ));
  }

  GetRNGstate();

  float h_t = h_upper;

  for(int t = 0; t < params->ntrees; t++) {
    for(int k = 0; k < K; k++) models[(size_t)k]->add_one();

    if(select_h && !greedy_h) {
      for(int k = 0; k < K; k++) {
        project_quantiles(
          models[(size_t)k]->curr_valid,
          models[(size_t)k]->nvalid,
          params->M,
          proj_valid_fold[(size_t)k]
        );
      }

      auto score_h = [&](float h) -> float {
        float s = 0.0;
        for(int k = 0; k < K; k++) {
          float sk = ldqg(
            models[(size_t)k]->targets,
            proj_valid_fold[(size_t)k],
            models[(size_t)k]->y_valid,
            models[(size_t)k]->nvalid,
            h
          );
          s += sk;
        }
        return s;
      };

      float h_prev = h_t;
      float obj_t;

      if(t == 0) obj_t = maximize_golden(score_h, h_lower, h_upper, h_t, step);
      else obj_t = maximize_grid(score_h, h_prev, h_t, step);

      if(best_t < 0 || obj_t > best_obj) {
        best_obj = obj_t;
        best_t = t;
        best_h = h_t;
      }

      if(t - best_t >= params->early_stopping_rounds) break;
    }
    else {
      float sum_wloss = 0.0;
      for(int k = 0; k < K; k++) {
        const Boosting_Model* m = models[(size_t)k].get();
        sum_wloss += (float)m->loss_vec[(size_t)t] * (float)m->nvalid;
      }

      if(best_t < 0 || sum_wloss < best_loss) {
        best_loss = sum_wloss;
        best_t = t;

        if(select_h && greedy_h) {
          for(int k = 0; k < K; k++) {
            const Boosting_Model* m = models[(size_t)k].get();
            best_valid_fold[(size_t)k] = m->curr_valid;
          }
        }
      }

      if(t - best_t >= params->early_stopping_rounds) break;
    }
  }

  if(select_h && greedy_h && best_t >= 0) {
    for(int k = 0; k < K; k++) {
      project_quantiles(
        best_valid_fold[(size_t)k], models[(size_t)k]->nvalid, params->M, proj_valid_fold[(size_t)k]
      );
    }

    auto score_h = [&](float h) -> float {
      float s = 0.0;
      for(int k = 0; k < K; k++) {
        float sk = ldqg(
          models[(size_t)k]->targets,
          proj_valid_fold[(size_t)k], models[(size_t)k]->y_valid, models[(size_t)k]->nvalid,
          h
        );
        s += sk;
      }
      return s;
    };

    float h_star = h_upper;
    best_obj = maximize_golden(score_h, h_lower, h_upper, h_star, step);
    best_h = h_star;
  }

  PutRNGstate();

  Protect pr;

  SEXP out = pr.add(allocVector(VECSXP, 2));
  SEXP names = pr.add(allocVector(STRSXP, 2));
  SEXP ntrees_out = pr.add(allocVector(INTSXP, 1));
  SEXP h_out = pr.add(allocVector(REALSXP, 1));

  INTEGER(ntrees_out)[0] = best_t + 1;
  REAL(h_out)[0] = select_h ? best_h : 0.0;

  SET_STRING_ELT(names, 0, mkChar("ntrees"));
  SET_STRING_ELT(names, 1, mkChar("h"));
  setAttrib(out, R_NamesSymbol, names);

  SET_VECTOR_ELT(out, 0, ntrees_out);
  SET_VECTOR_ELT(out, 1, h_out);

  pr.release();
  return out;
}

extern "C" SEXP C_pgb_predict(SEXP model_ptr, SEXP X_new_s) {
  void* p0 = R_ExternalPtrAddr(model_ptr);

  Boosted_Model* model = static_cast<Boosted_Model*>(p0);
  RMatrix X_new(X_new_s);

  int nnew = X_new.nrow;
  int M = model->M;
  int T = model->ntrees;

  Protect p;
  SEXP out = p.add(allocMatrix(REALSXP, nnew, M));

  for(int m = 0; m < M; m++) {
    float v = model->g0[(size_t)m];
    for(int i = 0; i < nnew; i++) REAL(out)[i + nnew * m] = (double)v;
  }

  std::vector<float> pred((size_t)nnew);
  std::vector<int> lid((size_t)nnew);

  for(int t = 0; t < T; t++) {
    const Tree& tr = *model->trees[(size_t)t];
    for(int i = 0; i < nnew; i++) {
      int id = leaf_id_one(tr, X_new, i);
      lid[(size_t)i] = id;
      pred[(size_t)i] = tr.nodes[(size_t)id].value;
    }

    for(int m = 0; m < M; m++) {
      for(int i = 0; i < nnew; i++) {
        const TreeNode& nd = tr.nodes[(size_t)lid[(size_t)i]];
        if((int)nd.gamma.size() == M) REAL(out)[i + nnew * m] += (double)(pred[(size_t)i] * nd.gamma[(size_t)m] * model->eta);
      }
    }
  }

  p.release();
  return out;
}

extern "C" SEXP predict_cde_pgb_cpp(SEXP predict_mat_s, SEXP targets_s, SEXP y_grid_s, SEXP h_s) {
  int* dm = INTEGER(Rf_getAttrib(predict_mat_s, R_DimSymbol));
  int n = dm[0];
  int M = dm[1];

  int ny = Rf_length(y_grid_s);
  int nt = Rf_length(targets_s);

  const double* pm = REAL(predict_mat_s);
  const double* targets = REAL(targets_s);
  const double* y_grid = REAL(y_grid_s);

  double h = Rf_asReal(h_s);
  double ih = 1.0 / h;

  double inv_den = 1.0 / (targets[nt - 1] - targets[0]);

  std::vector<double> w((size_t)nt - 1);
  for(int m = 0; m < nt - 1; ++m) w[(size_t)m] = targets[m + 1] - targets[m];

  std::vector<double> y_h((size_t)ny);
  for(int yp = 0; yp < ny; ++yp) y_h[(size_t)yp] = y_grid[yp] * ih;

  auto plaplace = [](double x) -> double {
    double e = 0.5 * std::exp(-std::fabs(x));
    return (x >= 0.0) ? (1.0 - e) : e;
  };

  Protect pr;
  SEXP out_s = pr.add(Rf_allocMatrix(REALSXP, n, ny));
  double* out = REAL(out_s);
  std::fill(out, out + (size_t)n * (size_t)ny, 0.0);

  std::vector<double> ql_h((size_t)n), qr_h((size_t)n), coef_nz((size_t)n), coef_nnz((size_t)n);
  std::vector<int> nz_idx, nnz_idx;
  nz_idx.reserve((size_t)n);
  nnz_idx.reserve((size_t)n);

  for(int m = 0; m < M - 1; ++m) {
    double w_m = w[(size_t)m];

    nz_idx.clear();
    nnz_idx.clear();

    const double* colL = pm + (size_t)n * (size_t)m;
    const double* colR = pm + (size_t)n * (size_t)(m + 1);

    for(int i = 0; i < n; ++i) {
      double ql = colL[i];
      double qr = colR[i];

      ql_h[(size_t)i] = ql * ih;

      if(qr > ql) {
        qr_h[(size_t)i] = qr * ih;
        coef_nz[(size_t)i] = w_m / (qr - ql);
        nz_idx.push_back(i);
      }
      else {
        coef_nnz[(size_t)i] = (w_m * ih) * 0.5;
        nnz_idx.push_back(i);
      }
    }

    for(int yp = 0; yp < ny; ++yp) {
      double yh = y_h[(size_t)yp];
      double* out_col = out + (size_t)n * (size_t)yp;

      for(int ii = 0; ii < (int)nz_idx.size(); ++ii) {
        int i = nz_idx[(size_t)ii];
        out_col[i] += coef_nz[(size_t)i] * (plaplace(yh - ql_h[(size_t)i]) - plaplace(yh - qr_h[(size_t)i]));
      }

      for(int ii = 0; ii < (int)nnz_idx.size(); ++ii) {
        int i = nnz_idx[(size_t)ii];
        out_col[i] += coef_nnz[(size_t)i] * std::exp(-std::fabs(yh - ql_h[(size_t)i]));
      }
    }
  }

  for(int yp = 0; yp < ny; ++yp) {
    double* out_col = out + (size_t)n * (size_t)yp;
    for(int i = 0; i < n; ++i) out_col[i] *= inv_den;
  }

  pr.release();
  return out_s;
}
