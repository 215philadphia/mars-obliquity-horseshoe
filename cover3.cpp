// Rigorous verification of covering relations N_a => N_b under P^k for the two-mode Mars spin model.
// P^k(u) = e^{i s2 k T} * Phi_{0 -> kT}(u), u = (x, y) = Re/Im of chi at t = 0 (rotating frame).
// h-set N = c + M [-1,1]^2 (column 0 = exit/unstable direction). Sufficient conditions checked (u = 1):
//   (S) f(N) lies in the strip |s| < 1 of N_b;  (E) f(left edge) and f(right edge) lie in u < -1 and u > 1
//   (or u > 1 and u < -1), in N_b coordinates. All enclosures by C0 Lohner (CAPD C0Rect2Set), interval arithmetic.
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <string>
#include <chrono>
#include "capd/capdlib.h"
using namespace capd;
using capd::autodiff::Node;

void vf(Node t, Node in[], int, Node out[], int, Node p[], int) {
  Node c1 = cos(p[1] * t), sn1 = sin(p[1] * t), c2 = cos(p[2] * t), sn2 = sin(p[2] * t);
  Node q = p[3] * c1 - p[4] * sn1 + p[5] * c2 - p[6] * sn2;
  Node pp = p[3] * sn1 + p[4] * c1 + p[5] * sn2 + p[6] * c2;
  Node qd = -p[1] * (p[3] * sn1 + p[4] * c1) - p[2] * (p[5] * sn2 + p[6] * c2);
  Node pd = p[1] * (p[3] * c1 - p[4] * sn1) + p[2] * (p[5] * c2 - p[6] * sn2);
  Node G = pp * qd - q * pd;
  Node r = sqrt(1 - pp * pp - q * q);
  Node A = 2 * (qd + pp * G) / r;
  Node B = 2 * (pd - q * G) / r;
  Node w = sqrt(1 - in[0] * in[0] - in[1] * in[1]);
  Node k = in[2] * w - 2 * G;
  out[0] = A * w - in[1] * k;
  out[1] = -B * w + in[0] * k;
  out[2] = 0 * in[2];
}

struct HSet { IVector c; IMatrix M, Minv; };

IMatrix inv2(const IMatrix& M) {  // 2x2 block, (3x3 input: alpha row/col handled by caller)
  interval det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
  IMatrix R(2, 2);
  R[0][0] = M[1][1] / det; R[0][1] = -M[0][1] / det;
  R[1][0] = -M[1][0] / det; R[1][1] = M[0][0] / det;
  return R;
}

IMap* F; IOdeSolver* SOL; ITimeMap* TM;
interval s2, T;
long nint = 0, nfail = 0;
double USPLIT = 16.0;

// enclosure of N_b-coordinates of P^k(c + M r0)
template <class SetT>
IVector imageT(const HSet& A, const HSet& B, int k, const IVector& r0) {
  SetT set(A.c, A.M, r0);
  interval tk = interval(k) * T;
  ++nint;
  try {
    IVector y = (*TM)(tk, set);
    (void)y;
  } catch (std::exception& e) {
    ++nfail;
    IVector big(3); big[0] = interval(-1e9, 1e9); big[1] = interval(-1e9, 1e9); big[2] = interval(-1e9, 1e9);
    return big;
  }
  interval ang = s2 * tk;
  IMatrix R(3, 3), Rinv(3, 3);
  R[0][0] = cos(ang); R[0][1] = -sin(ang); R[1][0] = sin(ang); R[1][1] = cos(ang); R[2][2] = 1;
  Rinv[0][0] = R[0][0]; Rinv[0][1] = R[1][0]; Rinv[1][0] = R[0][1]; Rinv[1][1] = R[1][1]; Rinv[2][2] = 1;
  IMatrix AM = B.Minv * R;
  IVector shift = Rinv * B.c;
  return set.affineTransformation(AM, shift);
}
int SETTYPE = 0;
IVector image(const HSet& A, const HSet& B, int k, const IVector& r0) {
  switch (SETTYPE) {
    case 1: return imageT<C0Pped2Set>(A, B, k, r0);
    case 2: return imageT<C0TripletonSet>(A, B, k, r0);
    case 3: return imageT<C0HOTripletonSet>(A, B, k, r0);
    case 4: return imageT<C0HORect2Set>(A, B, k, r0);
    default: return imageT<C0Rect2Set>(A, B, k, r0);
  }
}

// mean-value form enclosure: P^k(c + M r0) in N_b coords, using C1 Lohner for the derivative over the piece
IVector imageMV(const HSet& A, const HSet& B, int k, const IVector& r0) {
  IVector mid(2); mid[0] = interval(r0[0].mid().leftBound()); mid[1] = interval(r0[1].mid().leftBound());
  IVector x0 = A.c + A.M * mid;
  interval tk = interval(k) * T;
  interval ang = s2 * tk;
  IMatrix R(2, 2);
  R[0][0] = cos(ang); R[0][1] = -sin(ang); R[1][0] = sin(ang); R[1][1] = cos(ang);
  IMatrix AM = B.Minv * R;
  IVector y0, Dy;
  IMatrix D(2, 2);
  ++nint;
  try {
    C0Rect2Set p(x0);  // thin point (x0 has tiny width)
    y0 = (*TM)(tk, p);
    C1Rect2Set set(A.c + A.M * mid, A.M, r0 - mid);
    IVector y = (*TM)(tk, set, D);   // D = enclosure of DPhi over the piece (w.r.t. x)
    (void)y;
  } catch (std::exception& e) {
    ++nfail;
    IVector big(3); big[0] = interval(-1e9, 1e9); big[1] = interval(-1e9, 1e9); big[2] = interval(-1e9, 1e9);
    return big;
  }
  IVector dr = r0 - mid;
  return AM * y0 - B.Minv * B.c + (AM * (D * A.M)) * dr;
}
// recursive checks; return worst margin found (positive = verified)
int MAXD = 22;
double checkStrip(const HSet& A, const HSet& B, int k, interval u, interval s, int depth) {
  IVector r0(3); r0[0] = u; r0[1] = s; r0[2] = interval(-1.0, 1.0);
  IVector y = image(A, B, k, r0);
  double m = 1.0 - std::max(std::abs(y[1].leftBound()), std::abs(y[1].rightBound()));
  if (m > 0 || depth >= MAXD) return m;
  double m1, m2;
  if (USPLIT * (u.rightBound() - u.leftBound()) >= s.rightBound() - s.leftBound()) {
    interval um = interval(u.mid().leftBound());
    m1 = checkStrip(A, B, k, interval(u.leftBound(), um.rightBound()), s, depth + 1);
    m2 = checkStrip(A, B, k, interval(um.leftBound(), u.rightBound()), s, depth + 1);
  } else {
    interval sm = interval(s.mid().leftBound());
    m1 = checkStrip(A, B, k, u, interval(s.leftBound(), sm.rightBound()), depth + 1);
    m2 = checkStrip(A, B, k, u, interval(sm.leftBound(), s.rightBound()), depth + 1);
  }
  return std::min(m1, m2);
}
// edge at u = ue; want sign*y_u > 1
double checkEdge(const HSet& A, const HSet& B, int k, double ue, interval s, int sign, int depth) {
  IVector r0(3); r0[0] = interval(ue); r0[1] = s; r0[2] = interval(-1.0, 1.0);
  IVector y = image(A, B, k, r0);
  double m = (sign > 0) ? y[0].leftBound() - 1.0 : -y[0].rightBound() - 1.0;
  if (m > 0 || depth >= MAXD) return m;
  interval sm = interval(s.mid().leftBound());
  return std::min(checkEdge(A, B, k, ue, interval(s.leftBound(), sm.rightBound()), sign, depth + 1),
                  checkEdge(A, B, k, ue, interval(sm.leftBound(), s.rightBound()), sign, depth + 1));
}

int main(int argc, char* argv[]) {
  std::cout << std::setprecision(10);
  const char* hfile = argc > 1 ? argv[1] : "hsets.txt";
  const char* cfile = argc > 2 ? argv[2] : "covers.txt";
  int G = argc > 3 ? atoi(argv[3]) : 4;
  int order = argc > 4 ? atoi(argv[4]) : 20;
  IMap f(vf, 3, 3, 7);
  const double K = 1000.0;  // years -> kyr (time unit of the integration)
  double AREL = getenv("AREL") ? atof(getenv("AREL")) : 0.0;
  interval ALPHA0 = interval(4.0593449519301444e-05) * K;   // per kyr
  interval DALPHA = ALPHA0 * AREL;                          // half-width of the alpha interval
  f.setParameter(0, ALPHA0);
  f.setParameter(1, interval(-2.5215732856886984e-05) * K);
  f.setParameter(2, interval(-3.18559672277798e-05) * K);
  f.setParameter(3, interval(0.0008473277516062055));
  f.setParameter(4, interval(0.00031087729221316527));
  f.setParameter(5, interval(0.0006777280253663592));
  f.setParameter(6, interval(-0.0006026020599468268));
  s2 = interval(-3.18559672277798e-05) * K;
  T = abs(2 * interval::pi() / (interval(-2.5215732856886984e-05) * K - s2));
  IOdeSolver solver(f, order);
  if (getenv("TOL")) { double tol = atof(getenv("TOL")); solver.setAbsoluteTolerance(tol); solver.setRelativeTolerance(tol); }
  if (getenv("STEP")) { solver.setStep(interval(atof(getenv("STEP")))); solver.turnOffStepControl(); }
  ITimeMap tm(solver);
  F = &f; SOL = &solver; TM = &tm;
  if (getenv("SET")) SETTYPE = atoi(getenv("SET"));
  std::cout << "alpha rel half-width " << AREL << "  T (kyr) = " << T << "  order " << order << "  grid " << G << "\n";

  std::vector<HSet> H;
  {
    std::ifstream in(hfile);
    double a[6];
    while (in >> a[0] >> a[1] >> a[2] >> a[3] >> a[4] >> a[5]) {
      HSet h; h.c = IVector(3); h.M = IMatrix(3, 3);
      h.c[0] = a[0]; h.c[1] = a[1]; h.c[2] = ALPHA0.mid();
      h.M[0][0] = a[2]; h.M[0][1] = a[3]; h.M[1][0] = a[4]; h.M[1][1] = a[5];
      h.M[2][2] = (DALPHA.rightBound() > 0) ? interval(DALPHA.rightBound()) + (ALPHA0 - ALPHA0.mid()) * 0 : interval(0.0);
      IMatrix M2(2, 2); M2[0][0] = h.M[0][0]; M2[0][1] = h.M[0][1]; M2[1][0] = h.M[1][0]; M2[1][1] = h.M[1][1];
      IMatrix Mi2 = inv2(M2);
      h.Minv = IMatrix(3, 3);
      h.Minv[0][0] = Mi2[0][0]; h.Minv[0][1] = Mi2[0][1]; h.Minv[1][0] = Mi2[1][0]; h.Minv[1][1] = Mi2[1][1];
      h.Minv[2][2] = (DALPHA.rightBound() > 0) ? 1.0 / h.M[2][2] : interval(0.0);
      H.push_back(h);
    }
  }
  if (argc > 5 && std::string(argv[5]) == "edge") {
    // edge mode: edge a b k side orient n i0 i1   side: 0 left(u=-1) 1 right(u=+1) 2 bottom(s=-1) 3 top(s=+1)
    // orient = +1: left edge -> u < -1, right edge -> u > 1 ; orient = -1: reversed
    int a = atoi(argv[6]), b = atoi(argv[7]), k = atoi(argv[8]), side = atoi(argv[9]), orient = atoi(argv[10]);
    int n = atoi(argv[11]), i0 = atoi(argv[12]), i1 = atoi(argv[13]);
    double worst = 1e9;
    for (int i = i0; i < i1; ++i) {
      long n0 = nint;
      interval p(-1.0 + 2.0 * i / n, -1.0 + 2.0 * (i + 1) / n);
      double m;
      if (side == 0) m = checkEdge(H[a], H[b], k, -1.0, p, orient > 0 ? -1 : +1, 0);
      else if (side == 1) m = checkEdge(H[a], H[b], k, 1.0, p, orient > 0 ? +1 : -1, 0);
      else m = checkStrip(H[a], H[b], k, p, interval(side == 2 ? -1.0 : 1.0), 0);
      worst = std::min(worst, m);
      std::cout << "piece " << i << " margin " << m << " integrations " << (nint - n0) << std::endl;
    }
    std::cout << "RANGE " << i0 << " " << i1 << " of " << n << " side " << side << " worst " << worst
              << (worst > 0 ? " VERIFIED" : " FAILED") << std::endl;
    return worst > 0 ? 0 : 1;
  }
  if (argc > 5) {  // probe mode: a b k ulo uhi slo shi
    int a = atoi(argv[5]), b = atoi(argv[6]), k = atoi(argv[7]);
    IVector r0(3); r0[0] = interval(atof(argv[8]), atof(argv[9])); r0[1] = interval(atof(argv[10]), atof(argv[11])); r0[2] = interval(-1.0, 1.0);
    auto t0 = std::chrono::steady_clock::now();
    IVector y = getenv("MV") ? imageMV(H[a], H[b], k, r0) : image(H[a], H[b], k, r0);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "probe r0=" << r0 << " -> y=" << y << " fail=" << nfail << " t=" << secs << "\n";
    return 0;
  }
  std::ifstream cin_(cfile);
  int a, b, k;
  bool all = true;
  while (cin_ >> a >> b >> k) {
    auto t0 = std::chrono::steady_clock::now();
    long n0 = nint;
    // orientation from the centre-line images of the two edges
    IVector rl(3), rr(3); rl[0] = interval(-1.0); rl[1] = interval(0.0); rl[2] = interval(0.0); rr[0] = interval(1.0); rr[1] = interval(0.0); rr[2] = interval(0.0);
    IVector yl = image(H[a], H[b], k, rl), yr = image(H[a], H[b], k, rr);
    int sl = (yl[0].mid().leftBound() < yr[0].mid().leftBound()) ? -1 : +1;  // sign wanted for left edge
    double mS = 1e9, mL = 1e9, mR = 1e9;
    for (int i = 0; i < G; ++i)
      for (int j = 0; j < G; ++j) {
        interval u(-1.0 + 2.0 * i / G, -1.0 + 2.0 * (i + 1) / G), s(-1.0 + 2.0 * j / G, -1.0 + 2.0 * (j + 1) / G);
        mS = std::min(mS, checkStrip(H[a], H[b], k, u, s, 0));
      }
    for (int j = 0; j < G; ++j) {
      interval s(-1.0 + 2.0 * j / G, -1.0 + 2.0 * (j + 1) / G);
      mL = std::min(mL, checkEdge(H[a], H[b], k, -1.0, s, sl, 0));
      mR = std::min(mR, checkEdge(H[a], H[b], k, 1.0, s, -sl, 0));
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool ok = mS > 0 && mL > 0 && mR > 0;
    all = all && ok;
    std::cout << "N" << a << " => N" << b << " (P^" << k << "): " << (ok ? "VERIFIED" : "FAILED")
              << "  strip margin " << mS << "  left-edge margin " << mL << "  right-edge margin " << mR
              << "  orientation " << (sl < 0 ? "+1" : "-1") << "  integrations " << (nint - n0) << " (failed enclosures " << nfail << ")" << "  time " << secs << " s\n";
    std::cout.flush();
  }
  std::cout << (all ? "ALL COVERING RELATIONS VERIFIED" : "SOME COVERING RELATIONS NOT VERIFIED") << "\n";
  return all ? 0 : 1;
}
