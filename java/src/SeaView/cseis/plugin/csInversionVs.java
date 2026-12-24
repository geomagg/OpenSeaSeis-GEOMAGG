/* Vs inversion of picked Scholte phase velocities (Vp and density fixed)
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.util.Arrays;
import java.util.concurrent.atomic.AtomicBoolean;

/**
 * Inverts picked fundamental-mode phase velocities c(f) for the shear velocity of each layer and of the half-space;
 * thicknesses, Vp and density stay as given. Unknowns p = ln Vs. Objective
 * <pre>  Phi = (1/N) sum ( (c_obs - c(p)) / c_obs )^2  +  alpha^2 (1/n) sum ( p_i+1 - p_i )^2 </pre>
 * minimized by damped Gauss-Newton (Levenberg-Marquardt); the Jacobian by forward differences (1% in Vs),
 * Vs kept in [vsMin, min(vsMax, Vp/1.2)]. Forward problem: {@link csScholte}.
 */
public final class csInversionVs {
  private csInversionVs() {}

  public static final class Settings {
    public int iters = 15;
    public double alpha = 0.1, vsMin = 30, vsMax = 4000;
    /** true: the smoothing acts on the change from the start model (log Vs - log Vs_start), not on the profile itself.
     *  Used for the cells of the tomography, whose start model is the 1D reference: neighbouring layers can no longer
     *  trade +x% / -x% against each other, while the reference structure is kept. */
    public boolean smoothChange = false;
  }
  public static final class Result {
    public csScholte.Model model;
    public double[] cCalc;
    public double rms;          // RMS of the relative residuals
    public int iters, nMissing; // frequencies where the model has no fundamental mode
    public String stopReason = "";
  }
  public interface Progress { void step( int iter, Result current ); }

  /** Initial model: n layers down to zmax (thickness growing with depth), Vs from the picks (c ~ 0.9 Vs at depth ~ lambda/2.5) */
  public static csScholte.Model initialModel( double[] f, double[] c, int n, double zmax, double vp, double rho,
                                              double hw, double aw, double rw ) {
    csScholte.Model m = new csScholte.Model();
    m.hw = hw; m.aw = aw; m.rw = rw;
    m.h = new double[n]; m.a = new double[n + 1]; m.b = new double[n + 1]; m.r = new double[n + 1];
    // picks by wavelength
    int np = f.length;
    double[][] lc = new double[np][];
    for( int i = 0; i < np; i++ ) lc[i] = new double[]{ c[i] / f[i], c[i] };
    Arrays.sort( lc, ( x, y ) -> Double.compare( x[0], y[0] ) );
    double cMax = 0;
    for( double v : c ) cMax = Math.max( cMax, v );
    // thicknesses growing geometrically: the first ~ lambda_min/4, the sum = zmax
    double lmin = lc[0][0], h1 = Math.min( lmin / 4, zmax / n ), q = 1;
    if( n > 1 && h1 * n < zmax ) {
      double a = 1.0001, b = 10;
      for( int it = 0; it < 100; it++ ) { q = 0.5 * ( a + b ); if( h1 * ( Math.pow( q, n ) - 1 ) / ( q - 1 ) > zmax ) b = q; else a = q; }
    }
    double zPrev = 0, hi = h1;
    for( int i = 0; i < n; i++ ) {
      m.h[i] = ( i == n - 1 ) ? Math.max( hi, zmax - zPrev ) : hi;
      double z = zPrev + m.h[i];
      double cz = interp( lc, 2.5 * 0.5 * ( z + zPrev ) );
      m.b[i] = cz / 0.9;
      zPrev = z; hi *= q;
    }
    m.b[n] = Math.max( cMax / 0.88, m.b[n - 1] ) * 1.05;
    for( int i = 0; i <= n; i++ ) {
      m.a[i] = vp; m.r[i] = rho;
      m.b[i] = Math.min( m.b[i], vp / 1.2 );
    }
    return m;
  }
  private static double interp( double[][] lc, double l ) {
    if( l <= lc[0][0] ) return lc[0][1];
    for( int i = 1; i < lc.length; i++ ) if( l <= lc[i][0] ) {
      double w = ( l - lc[i - 1][0] ) / Math.max( 1e-12, lc[i][0] - lc[i - 1][0] );
      return lc[i - 1][1] * ( 1 - w ) + lc[i][1] * w;
    }
    return lc[lc.length - 1][1];
  }

  /** Thickness of the model [m] down to the top of the half-space (water not included) */
  public static double depth( csScholte.Model m ) { double z = 0; for( double h : m.h ) z += h; return z; }

  public static Result invert( csScholte.Model start, double[] f, double[] cObs, Settings s, Progress prog, AtomicBoolean stop ) {
    int np = f.length, nv = start.b.length;
    csScholte.Model m = start.copy();
    double[] lo = new double[nv], hi = new double[nv], p = new double[nv];
    for( int i = 0; i < nv; i++ ) {
      hi[i] = Math.log( Math.min( s.vsMax, m.a[i] / 1.2 ) );
      lo[i] = Math.min( Math.log( s.vsMin ), hi[i] );
      p[i] = clamp( Math.log( m.b[i] ), lo[i], hi[i] );
    }
    final double[] ref = s.smoothChange ? p.clone() : new double[nv];
    Result cur = evaluate( m, p, f, cObs, null );
    double phi = objective( cur, p, ref, s.alpha, np );
    if( prog != null ) prog.step( 0, cur );
    double mu = 0.01;
    int it = 0;
    String why = "número máximo de iterações";
    for( it = 1; it <= s.iters; it++ ) {
      if( stop != null && stop.get() ) { why = "interrompida"; it--; break; }
      // Jacobian of the relative residual r = (cObs - c)/cObs  ->  dr/dp = -(dc/dp)/cObs
      double[][] J = new double[np][nv];
      final double[] pc = p.clone();
      final double[] base = cur.cCalc;
      final double dp = 0.01;
      java.util.stream.IntStream.range( 0, nv ).forEach( j -> {
        double[] pp = pc.clone();
        double step = pp[j] + dp <= hi[j] ? dp : -dp;
        pp[j] += step;
        csScholte.Model mm = withVs( m, pp );
        double[] c2 = csScholte.dispersion( mm, f, base );
        for( int i = 0; i < np; i++ ) {
          J[i][j] = ( Double.isNaN( c2[i] ) || Double.isNaN( base[i] ) ) ? 0 : -( c2[i] - base[i] ) / step / cObs[i];
        }
      } );
      double[] r = residual( cur.cCalc, cObs );
      // normal equations
      double[][] A = new double[nv][nv];
      double[] g = new double[nv];
      for( int a = 0; a < nv; a++ ) {
        for( int b = 0; b < nv; b++ ) { double v = 0; for( int i = 0; i < np; i++ ) v += J[i][a] * J[i][b]; A[a][b] = v / np; }
        double v = 0; for( int i = 0; i < np; i++ ) v += J[i][a] * r[i]; g[a] = -v / np;
      }
      double wr = s.alpha * s.alpha / Math.max( 1, nv - 1 );
      for( int a = 0; a + 1 < nv; a++ ) {       // D^T D, D = first differences
        A[a][a] += wr; A[a + 1][a + 1] += wr; A[a][a + 1] -= wr; A[a + 1][a] -= wr;
        double d = ( p[a + 1] - ref[a + 1] ) - ( p[a] - ref[a] );
        g[a] -= wr * d; g[a + 1] += wr * d;       // -(D^T D p)
      }
      boolean accepted = false;
      for( int tries = 0; tries < 8 && !accepted; tries++ ) {
        double[][] B = new double[nv][];
        double tr = 0;
        for( int a = 0; a < nv; a++ ) tr += A[a][a];
        tr = Math.max( tr / nv, 1e-12 );
        for( int a = 0; a < nv; a++ ) { B[a] = A[a].clone(); B[a][a] += mu * ( A[a][a] + 1e-3 * tr ); }
        double[] d = solve( B, g.clone() );
        if( d == null ) { mu *= 10; continue; }
        double[] pn = new double[nv];
        double dmax = 0;
        for( int a = 0; a < nv; a++ ) dmax = Math.max( dmax, Math.abs( d[a] ) );
        double sc = dmax > 0.5 ? 0.5 / dmax : 1;          // at most a factor ~1.65 in Vs per iteration
        for( int a = 0; a < nv; a++ ) pn[a] = clamp( p[a] + sc * d[a], lo[a], hi[a] );
        Result trial = evaluate( m, pn, f, cObs, cur.cCalc );
        double phiN = objective( trial, pn, ref, s.alpha, np );
        if( trial.nMissing <= cur.nMissing && phiN < phi ) {
          double gain = ( phi - phiN ) / phi;
          p = pn; cur = trial; phi = phiN; accepted = true;
          mu = Math.max( 1e-6, mu / 3 );
          if( gain < 1e-4 ) { why = "convergiu"; break; }
        }
        else mu *= 10;
      }
      if( prog != null ) prog.step( it, cur );
      if( !accepted ) { why = "convergiu (sem melhora)"; break; }
      if( why.equals( "convergiu" ) ) break;
    }
    cur.iters = Math.min( it, s.iters );
    cur.stopReason = why;
    return cur;
  }

  private static Result evaluate( csScholte.Model m, double[] p, double[] f, double[] cObs, double[] guess ) {
    Result r = new Result();
    r.model = withVs( m, p );
    r.cCalc = csScholte.dispersion( r.model, f, guess );
    double s = 0;
    for( int i = 0; i < f.length; i++ ) {
      if( Double.isNaN( r.cCalc[i] ) ) { r.nMissing++; continue; }
      double e = ( cObs[i] - r.cCalc[i] ) / cObs[i];
      s += e * e;
    }
    r.rms = Math.sqrt( s / Math.max( 1, f.length - r.nMissing ) );
    return r;
  }
  private static double objective( Result r, double[] p, double[] ref, double alpha, int np ) {
    double s = r.rms * r.rms * ( np - r.nMissing ) + 0.25 * r.nMissing, d = 0;   // a missing frequency costs a 50% residual
    for( int a = 0; a + 1 < p.length; a++ ) { double e = ( p[a + 1] - ref[a + 1] ) - ( p[a] - ref[a] ); d += e * e; }
    return s / Math.max( 1, np ) + alpha * alpha * d / Math.max( 1, p.length - 1 );
  }
  private static double[] residual( double[] c, double[] cObs ) {
    double[] r = new double[c.length];
    for( int i = 0; i < c.length; i++ ) r[i] = Double.isNaN( c[i] ) ? 0 : ( cObs[i] - c[i] ) / cObs[i];
    return r;
  }
  static csScholte.Model withVs( csScholte.Model m, double[] p ) {
    csScholte.Model x = m.copy();
    for( int i = 0; i < p.length; i++ ) x.b[i] = Math.exp( p[i] );
    return x;
  }
  private static double clamp( double v, double a, double b ) { return Math.max( a, Math.min( b, v ) ); }

  /** Gaussian elimination with partial pivoting; null if singular */
  static double[] solve( double[][] A, double[] b ) {
    int n = b.length;
    for( int k = 0; k < n; k++ ) {
      int piv = k;
      for( int i = k + 1; i < n; i++ ) if( Math.abs( A[i][k] ) > Math.abs( A[piv][k] ) ) piv = i;
      if( Math.abs( A[piv][k] ) < 1e-300 ) return null;
      double[] t = A[k]; A[k] = A[piv]; A[piv] = t;
      double tb = b[k]; b[k] = b[piv]; b[piv] = tb;
      for( int i = k + 1; i < n; i++ ) {
        double fct = A[i][k] / A[k][k];
        if( fct == 0 ) continue;
        for( int j = k; j < n; j++ ) A[i][j] -= fct * A[k][j];
        b[i] -= fct * b[k];
      }
    }
    double[] x = new double[n];
    for( int i = n - 1; i >= 0; i-- ) {
      double v = b[i];
      for( int j = i + 1; j < n; j++ ) v -= A[i][j] * x[j];
      x[i] = v / A[i][i];
    }
    return x;
  }
}
