/* Figure 8 support (2026-11-24): identity (2.2) split by dyadic annulus of the primitive direction z.
 * A(n) = sum_{z primitive} S_n(z),  S_n(z) = sum_{s,t>=1} (n-W)^+(n-H)^+ for legs s z, t y(z),  y(z) = omega z / content.
 * Annulus k: 4^k <= |z|^2 < 4^{k+1}.  (S_n(z) = 0 unless |a|,|b| <= n-1.)
 * Prints, per k:  k  #primitive z with |a|,|b|<=n-1 in annulus  #primitive z in the FULL annulus (if 2^{k+1} <= Rfull)
 *                 sum_z S_n(z)  (exact)
 * and the total, which must equal star_count's A(n).
 * Usage: annuli p q n
 */
#include <stdio.h>
#include <stdlib.h>
#define KMAX 20
static long gcdl(long a, long b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { long t = a % b; a = b; b = t; } return a; }
static void pr128(__int128 x) { char buf[64]; int i = 63; buf[i] = 0; if (x == 0) { printf("0"); return; }
  while (x > 0) { buf[--i] = '0' + (int)(x % 10); x /= 10; } printf("%s", buf + i); }
static int kof(long r2) { int k = 0; while ((4L << (2 * k)) <= r2) k++; return k; }   /* 4^k <= r2 < 4^{k+1} */
int main(int argc, char **argv) {
  long p = atol(argv[1]), q = atol(argv[2]), n = atol(argv[3]), R = n - 1;
  __int128 S[KMAX] = {0}; long cnt[KMAX] = {0}, full[KMAX] = {0};
  #pragma omp parallel
  {
    __int128 Sl[KMAX] = {0}; long cl[KMAX] = {0};
    #pragma omp for schedule(dynamic, 8)
    for (long a = -R; a <= R; a++) for (long b = -R; b <= R; b++) {
      if (gcdl(a, b) != 1) continue;
      int k = kof(a * a + b * b); cl[k]++;
      long x = p * a - q * b, y = q * a + p * b, g = gcdl(x, y); long yx = x / g, yy = y / g;
      long za = labs(a) > labs(b) ? labs(a) : labs(b), ya = labs(yx) > labs(yy) ? labs(yx) : labs(yy);
      for (long s = 1; s * za <= R; s++) {
        long ux = s * a, uy = s * b;
        for (long t = 1; t * ya <= R; t++) {
          long vx = t * yx, vy = t * yy;
          long mxx = 0, mnx = 0, mxy = 0, mny = 0;
          if (ux > mxx) mxx = ux; if (ux < mnx) mnx = ux; if (vx > mxx) mxx = vx; if (vx < mnx) mnx = vx;
          if (uy > mxy) mxy = uy; if (uy < mny) mny = uy; if (vy > mxy) mxy = vy; if (vy < mny) mny = vy;
          long W = mxx - mnx, H = mxy - mny;
          if (W < n && H < n) Sl[k] += (__int128)(n - W) * (n - H);
        }
      }
    }
    #pragma omp critical
    for (int k = 0; k < KMAX; k++) { S[k] += Sl[k]; cnt[k] += cl[k]; }
  }
  /* full annulus counts for k with 2^{k+1} <= n (whole annulus inside the box searched above is not enough: count separately) */
  long Rf = 1; while (2 * Rf <= n) Rf *= 2;               /* largest power of two <= n */
  #pragma omp parallel
  {
    long fl[KMAX] = {0};
    #pragma omp for schedule(dynamic, 64)
    for (long a = -Rf; a <= Rf; a++) for (long b = -Rf; b <= Rf; b++) {
      long r2 = a * a + b * b; if (r2 == 0 || r2 >= Rf * Rf) continue;
      if (gcdl(a, b) == 1) fl[kof(r2)]++;
    }
    #pragma omp critical
    for (int k = 0; k < KMAX; k++) full[k] += fl[k];
  }
  __int128 tot = 0;
  for (int k = 0; k < KMAX; k++) {
    if (!cnt[k] && !S[k]) continue;
    tot += S[k];
    printf("%d %ld %ld ", k, cnt[k], (1L << (k + 1)) <= Rf ? full[k] : -1L); pr128(S[k]); printf("\n");
  }
  printf("total "); pr128(tot); printf("\n");
  return 0;
}
