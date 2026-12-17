import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.stream.IntStream;

/**
 * Tri4's certificate, the same to the byte, by fraction-free elimination. Tri4 makes one vector at a time and takes a
 * gcd after every projection; this updates the whole matrix a step at a time, on every core, and takes none until the
 * end. No number outgrows a minor of H, because each step divides exactly by the pivot before.
 *
 * A[j][k] is one matrix for two: right of the pivot's column it is (H w_j)_k, and left of it, the column included, the
 * vector w_j itself. w_j's own entry j is the pivot before, and is not stored. Since H is hermitian, (H w_j)_k for k < j
 * is the conjugate of (H w_k)_j and is not kept up to date. An entry is a1 + a2 i + (b1 + b2 i) w, as Cert.Z; a pivot
 * is real, m - r sqrt3, with m its a1 and r its a2.
 */
public class Elim {
  static final BigInteger O = BigInteger.ZERO, ONE = BigInteger.ONE, THREE = BigInteger.valueOf(3);
  static int n;

  /** Tri4's lattice and links. */
  static void setup(int[] L, int k, int kk, int q) {
    Tri4.L = L;
    int N = Tri4.N = L[0] * L[1] * L[2] * L[3];
    n = Tri4.n = 4 * N;
    Cert.Z[][] U = Tri4.U = new Cert.Z[4][N];
    for (int s = 0; s < N; s++) {
      int[] x = Tri4.coords(s);
      U[1][s] = Cert.zp(q * k * x[0]);
      U[0][s] = x[0] == L[0] - 1 ? Cert.zp(-q * k * L[0] * x[1]) : Cert.Z.ONE;
      U[3][s] = Cert.zp(q * kk * x[2]);
      U[2][s] = x[2] == L[2] - 1 ? Cert.zp(-q * kk * L[2] * x[3]) : Cert.Z.ONE;
    }
  }

  /** Row j is H e_j. */
  static BigInteger[][][] matrix() {
    BigInteger[][][] A = new BigInteger[n][n][];
    IntStream.range(0, n).parallel().forEach(j -> {
      Cert.Z[] e = new Cert.Z[n];
      Arrays.fill(e, Cert.Z.ZERO);
      e[j] = Cert.Z.ONE;
      Cert.Z[] h = Tri4.H(e);
      for (int k = 0; k < n; k++) A[j][k] = parts(h[k]);
    });
    return A;
  }

  static BigInteger[] parts(Cert.Z z) { return new BigInteger[] {z.a1(), z.a2(), z.b1(), z.b2()}; }
  static Cert.Z z(BigInteger[] p) { return new Cert.Z(p[0], p[1], p[2], p[3]); }
  static boolean isZero(BigInteger[] p) { return z(p).isZero(); }
  static BigInteger norm(BigInteger m, BigInteger r) { return m.multiply(m).subtract(r.multiply(r).multiply(THREE)); }

  /** (m - r sqrt3) z. */
  static BigInteger[] real(BigInteger m, BigInteger r, BigInteger[] z) {
    BigInteger[] o = new BigInteger[4];
    for (int c = 0; c < 4; c++) o[c] = m.multiply(z[c]);
    if (r.signum() != 0) {
      o[0] = o[0].add(r.multiply(z[3].shiftLeft(1).subtract(z[1])));
      o[1] = o[1].add(r.multiply(z[0].subtract(z[2].shiftLeft(1))));
      o[2] = o[2].add(r.multiply(z[3].subtract(z[1].shiftLeft(1))));
      o[3] = o[3].add(r.multiply(z[0].shiftLeft(1).subtract(z[2])));
    }
    return o;
  }

  /** Eliminates in place; returns the first pivot that is zero, or -1. */
  static int eliminate(BigInteger[][][] A) {
    BigInteger m = ONE, r = O; // the pivot before
    for (int p = 0; p < n; p++) {
      BigInteger[][] row = A[p];
      BigInteger[] d = row[p];
      if (!z(d).isReal()) throw new IllegalStateException("pivot " + p + " is not real");
      if (isZero(d)) return p;
      int P = p;
      BigInteger M = m, R = r.negate(), N = norm(m, r);
      IntStream.range(p + 1, n).parallel().forEach(j -> {
        BigInteger[] minus = parts(z(row[j]).star().neg()); // -(H w_j)_p
        boolean none = isZero(minus);
        for (int k = 0; k < n; k++) {
          if (k == P) { A[j][k] = minus; continue; }
          if (k > P && k < j) continue;
          BigInteger[] t = real(d[0], d[1], A[j][k]);
          if (!none) t = parts(z(t).add(z(minus).mul(z(row[k]))));
          t = real(M, R, t); // divided by the pivot before: times its conjugate, over its norm
          for (int c = 0; c < 4; c++) t[c] = t[c].divide(N);
          A[j][k] = t;
        }
      });
      m = d[0];
      r = d[1];
    }
    return -1;
  }

  /** The vectors w_0 .. w_j, primitive and with Tri4's signs: each entry 0 .. j of vector j. */
  static BigInteger[][][] vectors(BigInteger[][][] A) {
    // Tri4 multiplies a vector by the norm of each d it is projected on, of which the gcd leaves only the sign.
    int[] signs = new int[n];
    for (int p = 0; p < n; p++) {
      signs[p] = norm(A[p][p][0], A[p][p][1]).signum() * (p == 0 ? 1 : norm(A[p - 1][p - 1][0], A[p - 1][p - 1][1]).signum());
    }
    BigInteger[][][] out = new BigInteger[n][][];
    IntStream.range(0, n).parallel().forEach(j -> {
      BigInteger m = j == 0 ? ONE : A[j - 1][j - 1][0], r = j == 0 ? O : A[j - 1][j - 1][1];
      BigInteger[][] w = new BigInteger[j + 1][];
      w[j] = new BigInteger[] {norm(m, r), O, O, O}; // made an integer by the pivot's conjugate, as the rest is
      BigInteger g = w[j][0].abs();
      for (int i = 0; i < j; i++) {
        w[i] = real(m, r.negate(), A[j][i]);
        for (BigInteger v : w[i]) g = g.gcd(v);
      }
      int s = w[j][0].signum();
      for (int p = 0; p < j; p++) if (!isZero(A[p][j])) s *= signs[p];
      if (s < 0) g = g.negate();
      for (BigInteger[] e : w) for (int c = 0; c < 4; c++) e[c] = e[c].divide(g);
      out[j] = w;
    });
    return out;
  }

  /** The form of Tri4's name_flat.lean. */
  static String lean(String name, BigInteger[][][] w, boolean[] pos) {
    String[] rows = new String[n];
    IntStream.range(0, n).parallel().forEach(j -> {
      StringBuilder sb = new StringBuilder(" [");
      for (int c = 0; c <= j; c++) {
        BigInteger[] z = w[j][c];
        sb.append(c > 0 ? "," : "").append("⟨⟨" + z[0] + "," + z[1] + "⟩,⟨" + z[2] + "," + z[3] + "⟩⟩");
      }
      rows[j] = sb.append("]" + (j < n - 1 ? "," : "") + "\n").toString();
    });
    StringBuilder sb = new StringBuilder("def " + name + "_vecs : List (List Z12) := [\n");
    for (String row : rows) sb.append(row);
    sb.append("]\n\ndef " + name + "_pos : List ℕ := [");
    boolean first = true;
    for (int j = 0; j < n; j++) if (pos[j]) { sb.append(first ? "" : ", ").append(j); first = false; }
    return sb.append("]\n").toString();
  }

  public static void main(String[] a) throws Exception {
    setup(new int[] {Integer.parseInt(a[0]), Integer.parseInt(a[1]), Integer.parseInt(a[2]), Integer.parseInt(a[3])},
        Integer.parseInt(a[4]), Integer.parseInt(a[5]), Integer.parseInt(a[6]));
    long t0 = System.currentTimeMillis();
    BigInteger[][][] A = matrix();
    int zero = eliminate(A);
    if (zero >= 0) { System.out.println("isotropic pivot at " + zero); return; }
    boolean[] pos = new boolean[n]; // B(w_j, w_j) has the sign of this pivot over the one before
    int count = 0, last = 1;
    for (int j = 0; j < n; j++) {
      int s = z(A[j][j]).sign();
      pos[j] = s == last;
      if (pos[j]) count++;
      last = s;
    }
    BigInteger[][][] w = vectors(A);
    int maxbits = 0;
    for (BigInteger[][] v : w) for (BigInteger[] e : v) for (BigInteger x : e) maxbits = Math.max(maxbits, x.bitLength());
    if (a.length > 7) Files.writeString(Path.of(a[7] + "_flat.lean"), lean(a[7], w, pos));
    System.out.printf("pos=%d neg=%d sig/2=%d maxbits=%d t=%dms%n", count, n - count, (2 * count - n) / 2, maxbits, System.currentTimeMillis() - t0);
  }
}
