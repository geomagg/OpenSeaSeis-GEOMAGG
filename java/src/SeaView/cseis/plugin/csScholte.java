/* Phase velocity of the fundamental Scholte mode: water layer over elastic layers over a half-space
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

/**
 * Fundamental-mode Scholte (Rayleigh with no water) phase velocity c(f) of a 1-D model:
 * <pre>
 *   water: thickness hw (0 = no water: free surface), Vp aw, density rw      (free surface on top)
 *   solid layers i = 0..n-1: thickness h[i], Vp a[i], Vs b[i], density r[i]
 *   half-space: a[n], b[n], r[n]
 * </pre>
 * P-SV motion-stress vector y = (U, W, T, S) for fields ~ exp( i (k x - w t) ), z down:
 * ux = U, uz = -i W, sxz = T, szz = i S (all real for real k, w), dy/dz = A y. The two solutions that decay
 * into the half-space are carried up to the sea floor as their 2x2 minors (compound matrix, Dunkin 1965),
 * which keeps the computation stable in thick evanescent layers. At the sea floor sxz = 0 and the ratio
 * szz/uz is the one of the water column with a free surface: (W, S) = ( cosh(nu hw), rw w^2 sinh(nu hw)/nu ),
 * nu^2 = k^2 - w^2/aw^2. Secular function F(c) = Wf m(T,S) + Sf m(W,T); its first root above the lowest
 * velocity is the fundamental mode.
 */
public final class csScholte {
  private csScholte() {}

  /** 1-D model; SI units (m, m/s, kg/m3). a, b, r have n+1 values (the last one = half-space). */
  public static final class Model {
    public double hw, aw = 1500, rw = 1030;
    public double[] h, a, b, r;
    public int n() { return h.length; }
    public Model copy() {
      Model m = new Model();
      m.hw = hw; m.aw = aw; m.rw = rw;
      m.h = h.clone(); m.a = a.clone(); m.b = b.clone(); m.r = r.clone();
      return m;
    }
    public double minVs() { double v = Double.MAX_VALUE; for( double x : b ) v = Math.min( v, x ); return v; }
    /**
     * Highest velocity of a trapped mode: the half-space Vs. The water does NOT limit it: the water column is closed by the
     * free surface, so at long wavelengths (lambda >> water depth) the fundamental mode tends to the Rayleigh velocity of the
     * solid and can be faster than the water Vp (the field in the water is then oscillatory in depth, not evanescent).
     */
    public double maxC() { return b[b.length - 1]; }
  }

  // minors (i<j) of the components U=0, W=1, T=2, S=3
  private static final int[][] PAIRS = { {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3} };
  private static final int[][] IDX = new int[4][4];
  static {
    for( int[] row : IDX ) java.util.Arrays.fill( row, -1 );
    for( int p = 0; p < 6; p++ ) { IDX[PAIRS[p][0]][PAIRS[p][1]] = p; IDX[PAIRS[p][1]][PAIRS[p][0]] = p; }
  }

  /** dy/dz = A y of a solid layer; stresses scaled by sc = rho0 w c (keeps the matrix entries of the same order) */
  static double[][] systemMatrix( double a, double b, double r, double w, double k, double sc ) {
    double mu = r * b * b, lam = r * a * a - 2 * mu, l2m = lam + 2 * mu;
    return new double[][]{
      { 0, -k, sc / mu, 0 },
      { lam * k / l2m, 0, 0, -sc / l2m },
      { ( -r * w * w + 4 * k * k * mu * ( lam + mu ) / l2m ) / sc, 0, 0, k * lam / l2m },
      { 0, r * w * w / sc, -k, 0 } };
  }
  /** Generator of the minors: dm/dz = B m, m_ij = y1_i y2_j - y1_j y2_i */
  static double[][] compound( double[][] A ) {
    double[][] B = new double[6][6];
    for( int p = 0; p < 6; p++ ) {
      int i = PAIRS[p][0], j = PAIRS[p][1];
      for( int q = 0; q < 4; q++ ) {
        // A_iq m_qj
        if( q != j ) { int t = IDX[q][j]; B[p][t] += ( q < j ? 1 : -1 ) * A[i][q]; }
        // A_jq m_iq
        if( q != i ) { int t = IDX[i][q]; B[p][t] += ( i < q ? 1 : -1 ) * A[j][q]; }
      }
    }
    return B;
  }
  /** exp(M) of a small matrix: scaling and squaring with a Taylor series */
  static double[][] expm( double[][] M ) {
    int n = M.length;
    double nrm = 0;
    for( double[] row : M ) { double s = 0; for( double v : row ) s += Math.abs( v ); nrm = Math.max( nrm, s ); }
    int sq = Math.max( 0, (int)Math.ceil( Math.log( nrm / 0.5 ) / Math.log( 2 ) ) );
    double f = Math.pow( 2, -sq );
    double[][] X = new double[n][n], E = new double[n][n], T = new double[n][n];
    for( int i = 0; i < n; i++ ) for( int j = 0; j < n; j++ ) X[i][j] = M[i][j] * f;
    for( int i = 0; i < n; i++ ) { E[i][i] = 1; T[i][i] = 1; }
    for( int t = 1; t <= 14; t++ ) {
      T = mul( T, X );
      double c = 1.0 / t;
      for( int i = 0; i < n; i++ ) for( int j = 0; j < n; j++ ) { T[i][j] *= c; E[i][j] += T[i][j]; }
    }
    for( int s = 0; s < sq; s++ ) E = mul( E, E );
    return E;
  }
  private static double[][] mul( double[][] P, double[][] Q ) {
    int n = P.length;
    double[][] R = new double[n][n];
    for( int i = 0; i < n; i++ ) for( int k = 0; k < n; k++ ) { double p = P[i][k]; if( p == 0 ) continue; for( int j = 0; j < n; j++ ) R[i][j] += p * Q[k][j]; }
    return R;
  }

  /** Secular function at frequency f and phase velocity c (only its sign and zeros matter); NaN if c >= half-space Vs */
  public static double secular( Model m, double f, double c ) {
    double w = 2 * Math.PI * f, k = w / c, sc = 1000.0 * w * c;
    int n = m.n();
    double ah = m.a[n], bh = m.b[n], rh = m.r[n];
    double rp2 = k * k - w * w / ( ah * ah ), rs2 = k * k - w * w / ( bh * bh );
    if( rs2 <= 0 || rp2 <= 0 ) return Double.NaN;
    double rp = Math.sqrt( rp2 ), rs = Math.sqrt( rs2 ), mu = rh * bh * bh;
    // half-space solutions decaying with depth (eigenvalues -rp, -rs of A)
    double[] vp = { k, -rp, -2 * mu * k * rp / sc, ( rh * w * w - 2 * mu * k * k ) / sc };
    double[] vs = { rs, -k, -mu * ( k * k + rs2 ) / sc, -2 * mu * k * rs / sc };
    double[] mm = new double[6];
    for( int p = 0; p < 6; p++ ) { int i = PAIRS[p][0], j = PAIRS[p][1]; mm[p] = vp[i] * vs[j] - vp[j] * vs[i]; }
    normalize( mm );
    // up through the layers: m(z - h) = exp( -B h ) m(z)
    for( int l = n - 1; l >= 0; l-- ) {
      if( m.h[l] <= 0 ) continue;
      double[][] B = compound( systemMatrix( m.a[l], m.b[l], m.r[l], w, k, sc ) );
      // split very thick layers so that exp() stays far from overflow
      double grow = 0;
      for( double[] row : B ) { double s = 0; for( double v : row ) s += Math.abs( v ); grow = Math.max( grow, s ); }
      int nsub = Math.max( 1, (int)Math.ceil( grow * m.h[l] / 200.0 ) );
      double hs = m.h[l] / nsub;
      double[][] M = new double[6][6];
      for( int i = 0; i < 6; i++ ) for( int j = 0; j < 6; j++ ) M[i][j] = -B[i][j] * hs;
      double[][] E = expm( M );
      for( int s = 0; s < nsub; s++ ) {
        double[] o = new double[6];
        for( int i = 0; i < 6; i++ ) { double v = 0; for( int j = 0; j < 6; j++ ) v += E[i][j] * mm[j]; o[i] = v; }
        mm = o;
        normalize( mm );
      }
    }
    // water column with a free surface on top
    double wf = 1, sf = 0;
    if( m.hw > 0 ) {
      double nu2 = k * k - w * w / ( m.aw * m.aw ), H = m.hw;
      if( nu2 > 0 ) {
        double nu = Math.sqrt( nu2 );
        sf = m.rw * w * w * Math.tanh( nu * H ) / nu / sc;           // both divided by cosh(nu H) > 0
      }
      else {
        double s = Math.sqrt( -nu2 );
        wf = Math.cos( s * H );
        sf = s * H < 1e-12 ? m.rw * w * w * H / sc : m.rw * w * w * Math.sin( s * H ) / s / sc;
      }
    }
    // F = Wf m(T,S) - Sf m(T,W),  m(T,W) = -m(W,T)
    return wf * mm[5] + sf * mm[3];
  }
  private static void normalize( double[] v ) {
    double mx = 0;
    for( double x : v ) mx = Math.max( mx, Math.abs( x ) );
    if( mx > 0 ) for( int i = 0; i < v.length; i++ ) v[i] /= mx;
  }

  /**
   * Fundamental-mode phase velocity at f: the first sign change of F scanning c upward from cLow (steps of 0.4%),
   * refined by bisection. guess > 0: scan only around it first (+/- 8%), the whole range if nothing is found there.
   * NaN when there is no root below the highest allowed velocity.
   */
  public static double phaseVelocity( Model m, double f, double guess ) {
    double cmax = m.maxC() * ( 1 - 1e-9 ), cmin = 0.5 * m.minVs();
    if( guess > 0 ) {
      double lo = Math.max( cmin, guess * 0.92 ), hi = Math.min( cmax, guess * 1.08 );
      double r = scan( m, f, lo, hi, 1.002 );
      if( !Double.isNaN( r ) ) {
        // must be the first root: nothing between cmin and lo
        if( Double.isNaN( scan( m, f, cmin, lo, 1.004 ) ) ) return r;
      }
    }
    return scan( m, f, cmin, cmax, 1.004 );
  }
  private static double scan( Model m, double f, double lo, double hi, double step ) {
    if( !( hi > lo ) ) return Double.NaN;
    double c0 = lo, f0 = secular( m, f, c0 );
    while( c0 < hi ) {
      double c1 = Math.min( hi, c0 * step ), f1 = secular( m, f, c1 );
      if( !Double.isNaN( f0 ) && !Double.isNaN( f1 ) && ( f0 == 0 || f0 * f1 < 0 ) ) return f0 == 0 ? c0 : bisect( m, f, c0, c1, f0 );
      c0 = c1; f0 = f1;
      if( c1 >= hi ) break;
    }
    return Double.NaN;
  }
  private static double bisect( Model m, double f, double a, double b, double fa ) {
    for( int it = 0; it < 50 && b - a > 1e-7 * b; it++ ) {
      double c = 0.5 * ( a + b ), fc = secular( m, f, c );
      if( Double.isNaN( fc ) ) return Double.NaN;
      if( fa * fc <= 0 ) b = c; else { a = c; fa = fc; }
    }
    return 0.5 * ( a + b );
  }

  /** c(f) at all the frequencies, in parallel; guesses may be null */
  public static double[] dispersion( Model m, double[] f, double[] guess ) {
    double[] c = new double[f.length];
    java.util.stream.IntStream.range( 0, f.length ).parallel().forEach( i -> c[i] = phaseVelocity( m, f[i], guess == null ? 0 : guess[i] ) );
    return c;
  }
}
