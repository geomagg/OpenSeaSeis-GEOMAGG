/* Tomography of ambient-noise Scholte waves: phase velocity of every node pair (phase-matched filter +
   zero crossings of the real spectrum, branch chosen with the reference curve of the supergather)
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import cseis.jni.csNativeSeismicReader;
import cseis.seis.csHeader;
import cseis.seis.csSeismicTrace;
import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Phase velocity c(f) of each pair of {@code pares.cseis} (written by {@link csTomoXcorr}).
 * <p>
 * 1. Sum of the two sides s(t) = C(t) + C(-t), t &gt;= 0.<br>
 * 2. Phase-matched filter (optional): S(f) &middot; exp(+i 2&pi; f r / c_ref(f)) moves the Scholte wave that follows
 *    the reference curve to t ~ 0; only |t| &lt;= Tw is kept (cosine taper), which removes the faster guided
 *    waves and late noise; then the phase is put back.<br>
 * 3. Real part of the spectrum R(f) = sum s(t) cos(2&pi; f t) ~ J0(2&pi; f r / c) (diffuse field, Aki/Ekström 2009).
 *    At each zero crossing f_n of R: c = 2&pi; f_n r / z_m, z_m = m-th zero of J0. The branch (m = n + shift)
 *    is the one closest to the reference curve; crossings farther than the tolerance from the reference,
 *    with r &lt; (min r/&lambda;)&middot;&lambda; or outside the reference band are discarded.<br>
 * 4. The accepted crossings of a pair are interpolated (linear, no extrapolation) on a regular frequency grid.<br>
 * 5. With the phase-matched filter: Scholte asymmetry A = (E+ - E-)/(E+ + E-), with E+ / E- the energy in |t| &lt;= Tw of
 *    the causal / acausal side, each one filtered alone. A time window r/c_max..r/c_min would not do: the guided modes have
 *    phase velocity above the water velocity but group velocity below it (c U ~ c_w^2), so their envelope falls in the
 *    Scholte time window. A &gt; 0: the wave goes from A to B (arrives from azim + 180). Diffuse field: A ~ 0.
 */
public final class csTomoPick {
  private csTomoPick() {}

  public static final class Params {
    public double fmin = 0.0, fmax = 0.0;     // [Hz]; 0 = band of the reference curve
    public boolean pmf = true;                // phase-matched filter
    public double tw = 5.0;                   // half width of the window after the phase compensation [s]
    public double tol = 0.20;                 // max relative distance to the reference
    public double minWl = 1.0;                // minimum r / lambda
    public double minSnr = 5.0;               // pairs with lower SNR (header snr) are skipped
    public double df = 0.02;                  // frequency grid of the output table [Hz]
    public double maxGapHz = 0.0;             // no interpolation between accepted crossings farther apart; 0 = automatic (3 x mean spacing of the crossings)
  }

  /** Reference curve: picks of a CSV exported by the f-c window (rows "pick,f,c,..."), the CSV of the Vs inversion
      (rows after the header "frequencia_Hz,c_pick_m_s,..."), or plain "f,c" / "f c" rows */
  public static final class Ref {
    public double[] f, c;
    public double at( double fr ) {
      if( fr <= f[0] ) return c[0];
      if( fr >= f[f.length - 1] ) return c[c.length - 1];
      int i = 1;
      while( f[i] < fr ) i++;
      double w = ( fr - f[i - 1] ) / ( f[i] - f[i - 1] );
      return c[i - 1] + w * ( c[i] - c[i - 1] );
    }
    public double fmin() { return f[0]; }
    public double fmax() { return f[f.length - 1]; }
  }

  public static Ref readRef( File file ) throws IOException {
    List<double[]> picks = new ArrayList<double[]>(), plain = new ArrayList<double[]>(), inv = new ArrayList<double[]>();
    try( BufferedReader r = Files.newBufferedReader( file.toPath(), StandardCharsets.UTF_8 ) ) {
      String s;
      boolean inInv = false, sawInv = false;
      while( ( s = r.readLine() ) != null ) {
        s = s.trim();
        if( s.isEmpty() || s.startsWith( "#" ) ) { if( s.isEmpty() ) inInv = false; continue; }
        if( s.startsWith( "frequencia_Hz" ) && s.contains( "c_pick" ) ) { inInv = true; sawInv = true; continue; }
        String[] t = s.split( "[,;\\s]+" );
        if( inInv ) {
          try { inv.add( new double[]{ Double.parseDouble( t[0] ), Double.parseDouble( t[1] ) } ); } catch( Exception e ) { /* skip */ }
          continue;
        }
        if( s.startsWith( "camada" ) ) sawInv = true;
        if( sawInv ) continue;              // model table of the inversion file
        try {
          if( t[0].equalsIgnoreCase( "pick" ) && t.length >= 3 ) picks.add( new double[]{ Double.parseDouble( t[1] ), Double.parseDouble( t[2] ) } );
          else if( t.length >= 2 && Character.isDigit( t[0].charAt( 0 ) ) ) plain.add( new double[]{ Double.parseDouble( t[0] ), Double.parseDouble( t[1] ) } );
        }
        catch( NumberFormatException e ) { /* header or other row */ }
      }
    }
    List<double[]> use = !picks.isEmpty() ? picks : !inv.isEmpty() ? inv : plain;
    if( use.size() < 2 ) throw new IOException( "A curva de referência precisa de pelo menos 2 picks (linhas 'pick,f,c' do CSV da Dispersão f-c): " + file );
    use.sort( ( a, b ) -> Double.compare( a[0], b[0] ) );
    List<double[]> u = new ArrayList<double[]>();
    for( double[] p : use ) if( u.isEmpty() || p[0] > u.get( u.size() - 1 )[0] + 1e-9 ) u.add( p );
    Ref ref = new Ref();
    ref.f = new double[u.size()]; ref.c = new double[u.size()];
    for( int i = 0; i < u.size(); i++ ) { ref.f[i] = u.get( i )[0]; ref.c[i] = u.get( i )[1]; }
    return ref;
  }

  public static final class PairPick {
    public int trc, lineA, rcvA, lineB, rcvB, nwin;
    public double ax, ay, bx, by, dist, azim, snr;
    public float[] sym, filtered;
    float[] anti;                                               // C(t) - C(-t), t >= 0; freed after the measurement
    public double asym = Double.NaN;                            // Scholte asymmetry (phase-matched filter), NaN = not measured
    public List<double[]> cross = new ArrayList<double[]>();   // accepted: f, c, m
    public int nCross;                                         // all zero crossings in the band
    public int shift;
    public double[] grid;                                       // c on the frequency grid (NaN = no value)
    public String skipped = "";
  }

  public static final class Result {
    public List<PairPick> pairs = new ArrayList<PairPick>();
    public double[] freqs;
    public double fmin, fmax, dt;
    public Ref ref;
    public int nl;
  }

  public interface Progress { boolean step( int done, int total ); }

  //------------------------------------------------------------------
  public static Result run( File pairsFile, Ref ref, Params p, Progress prog ) throws Exception {
    Result res = new Result();
    res.ref = ref;
    double fmin = p.fmin > 0 ? Math.max( p.fmin, ref.fmin() ) : ref.fmin();
    double fmax = p.fmax > 0 ? Math.min( p.fmax, ref.fmax() ) : ref.fmax();
    if( fmax <= fmin ) throw new Exception( "Faixa de frequência vazia (a curva de referência vai de " + ref.fmin() + " a " + ref.fmax() + " Hz)" );
    res.fmin = fmin; res.fmax = fmax;
    int ng = (int)Math.floor( ( fmax - fmin ) / p.df + 1e-9 ) + 1;
    res.freqs = new double[ng];
    for( int i = 0; i < ng; i++ ) res.freqs[i] = fmin + i * p.df;

    //--- read the pairs (two sides, lag 0 in the middle)
    csNativeSeismicReader rd = new csNativeSeismicReader( pairsFile.getPath() );
    try {
      int ns = rd.numSamples(), nh = rd.numHeaders(), ntr = rd.numTraces();
      double dt = rd.sampleInt() / 1000.0;
      int nl = ( ns - 1 ) / 2;
      res.dt = dt; res.nl = nl;
      String[] names = new String[nh];
      for( int i = 0; i < nh; i++ ) names[i] = rd.headerName( i );
      int[] ih = new int[]{ idx( names, "trcno" ), idx( names, "line_a" ), idx( names, "rcv_a" ), idx( names, "line_b" ), idx( names, "rcv_b" ),
                            idx( names, "sou_x" ), idx( names, "sou_y" ), idx( names, "rec_x" ), idx( names, "rec_y" ),
                            idx( names, "offset" ), idx( names, "azim" ), idx( names, "snr" ), idx( names, "nwin" ) };
      if( ih[9] < 0 ) throw new Exception( "O arquivo não tem o cabeçalho 'offset': " + pairsFile );
      csSeismicTrace t = new csSeismicTrace( ns, nh );
      for( int k = 0; k < ntr; k++ ) {
        if( !rd.getNextTrace( t ) ) break;
        csHeader[] h = t.headerValues();
        PairPick pp = new PairPick();
        pp.trc = ih[0] >= 0 ? h[ih[0]].intValue() : k + 1;
        pp.lineA = iv( h, ih[1] ); pp.rcvA = iv( h, ih[2] ); pp.lineB = iv( h, ih[3] ); pp.rcvB = iv( h, ih[4] );
        pp.ax = dv( h, ih[5] ); pp.ay = dv( h, ih[6] ); pp.bx = dv( h, ih[7] ); pp.by = dv( h, ih[8] );
        pp.dist = dv( h, ih[9] ); pp.azim = dv( h, ih[10] ); pp.snr = ih[11] >= 0 ? dv( h, ih[11] ) : Double.POSITIVE_INFINITY;
        pp.nwin = iv( h, ih[12] );
        float[] s = t.samples();
        pp.sym = new float[nl + 1];
        pp.sym[0] = s[nl];
        for( int l = 1; l <= nl; l++ ) pp.sym[l] = s[nl + l] + s[nl - l];
        if( p.pmf ) {
          pp.anti = new float[nl + 1];
          for( int l = 1; l <= nl; l++ ) pp.anti[l] = s[nl + l] - s[nl - l];
        }
        res.pairs.add( pp );
      }
    }
    finally { rd.closeFile(); }

    //--- each pair
    int np = res.pairs.size();
    int[] done = { 0 };
    IntStream.range( 0, np ).parallel().forEach( i -> {
      measure( res.pairs.get( i ), res, p );
      synchronized( done ) { done[0]++; if( prog != null && ( done[0] % 20 == 0 || done[0] == np ) ) prog.step( done[0], np ); }
    } );
    return res;
  }

  private static int idx( String[] names, String n ) { for( int i = 0; i < names.length; i++ ) if( names[i].equals( n ) ) return i; return -1; }
  private static int iv( csHeader[] h, int i ) { return i >= 0 ? h[i].intValue() : 0; }
  private static double dv( csHeader[] h, int i ) { return i >= 0 ? h[i].doubleValue() : 0.0; }

  /** First zeros of J0; higher ones by McMahon's expansion */
  private static final double[] J0Z = { 2.404825557695773, 5.520078110286311, 8.653727912911013, 11.79153443901428, 14.93091770848779,
                                        18.07106396791092, 21.21163662987926, 24.35247153074930, 27.49347913204025, 30.63460646843198 };
  static double j0zero( int m ) {
    if( m <= J0Z.length ) return J0Z[m - 1];
    double b = ( m - 0.25 ) * Math.PI;
    return b + 1.0 / ( 8 * b ) - 124.0 / ( 3 * Math.pow( 8 * b, 3 ) );
  }

  static void measure( PairPick pp, Result res, Params p ) {
    try { measure0( pp, res, p ); }
    finally { pp.anti = null; }
  }
  private static void measure0( PairPick pp, Result res, Params p ) {
    if( pp.snr < p.minSnr ) { pp.skipped = "SNR"; return; }
    if( pp.nwin == 0 || pp.dist <= 0 ) { pp.skipped = "sem dado"; return; }
    double dt = res.dt, r = pp.dist;
    int n = pp.sym.length;
    int nfft = 1;
    while( nfft < 8 * n ) nfft *= 2;
    double df = 1.0 / ( nfft * dt );
    if( p.pmf && pp.anti != null ) {
      double ep = pmEnergy( pp.sym, pp.anti, +1, nfft, dt, r, res.ref, p.tw ), em = pmEnergy( pp.sym, pp.anti, -1, nfft, dt, r, res.ref, p.tw );
      if( ep + em > 0 ) pp.asym = ( ep - em ) / ( ep + em );
    }
    double[] re = new double[nfft], im = new double[nfft];
    for( int l = 0; l < n; l++ ) re[l] = pp.sym[l];
    csClockXcorr.fft( re, im );
    if( p.pmf ) {
      // zero outside the band of the reference (a little wider), compensate the phase, window, undo
      double f0 = Math.max( df, res.ref.fmin() * 0.8 ), f1 = res.ref.fmax() * 1.2;
      for( int k = 0; k <= nfft / 2; k++ ) {
        double f = k * df;
        double w = band( f, f0, f1, 0.1 * ( f1 - f0 ) );
        double ph = ( f > 0 ) ? 2 * Math.PI * f * r / res.ref.at( f ) : 0.0;
        double cr = Math.cos( ph ) * w, ci = Math.sin( ph ) * w;
        double a = re[k], b = im[k];
        re[k] = a * cr - b * ci; im[k] = a * ci + b * cr;
        if( k > 0 && k < nfft / 2 ) { re[nfft - k] = re[k]; im[nfft - k] = -im[k]; }
      }
      im[0] = 0; im[nfft / 2] = 0;
      csClockXcorr.ifft( re, im );
      int iw = (int)Math.round( p.tw / dt ), it = Math.max( 1, (int)Math.round( 0.4 * p.tw / dt ) );
      for( int j = 0; j < nfft; j++ ) {
        int lag = ( j <= nfft / 2 ) ? j : j - nfft;
        int a = Math.abs( lag );
        double w = ( a <= iw ) ? 1.0 : ( a <= iw + it ) ? 0.5 + 0.5 * Math.cos( Math.PI * ( a - iw ) / it ) : 0.0;
        re[j] *= w; im[j] = 0;
      }
      csClockXcorr.fft( re, im );
      for( int k = 0; k <= nfft / 2; k++ ) {
        double f = k * df;
        double ph = ( f > 0 ) ? -2 * Math.PI * f * r / res.ref.at( f ) : 0.0;
        double cr = Math.cos( ph ), ci = Math.sin( ph );
        double a = re[k], b = im[k];
        re[k] = a * cr - b * ci; im[k] = a * ci + b * cr;
        if( k > 0 && k < nfft / 2 ) { re[nfft - k] = re[k]; im[nfft - k] = -im[k]; }
      }
      im[0] = 0; im[nfft / 2] = 0;
      double[] sre = re.clone(), sim = im.clone();
      csClockXcorr.ifft( sre, sim );
      pp.filtered = new float[n];
      for( int l = 0; l < n; l++ ) pp.filtered[l] = (float)sre[l];
    }
    // real part of the spectrum of the one-sided sum = cosine transform
    int k0 = (int)Math.ceil( res.fmin / df ), k1 = (int)Math.floor( res.fmax / df );
    List<Double> zc = new ArrayList<Double>();
    for( int k = Math.max( 1, k0 ); k < k1; k++ ) {
      double a = re[k], b = re[k + 1];
      if( a == 0.0 ) continue;
      if( a * b < 0 ) zc.add( ( k + a / ( a - b ) ) * df );
    }
    pp.nCross = zc.size();
    if( zc.isEmpty() ) { pp.skipped = "sem cruzamentos"; return; }
    // branch: m = n + shift, n = 1.. (index of the crossing in the band); shift chosen with the reference
    double best = Double.MAX_VALUE;
    int bestShift = 0;
    for( int shift = 0; shift < 200; shift++ ) {
      double mis = 0;
      for( int i = 0; i < zc.size(); i++ ) {
        double f = zc.get( i ), c = 2 * Math.PI * f * r / j0zero( i + 1 + shift ), cr = res.ref.at( f );
        double e = ( c - cr ) / cr;
        mis += Math.min( e * e, 4 * p.tol * p.tol );
      }
      if( mis < best ) { best = mis; bestShift = shift; }
    }
    pp.shift = bestShift;
    for( int i = 0; i < zc.size(); i++ ) {
      double f = zc.get( i );
      int m = i + 1 + bestShift;
      double c = 2 * Math.PI * f * r / j0zero( m ), cr = res.ref.at( f );
      if( Math.abs( c - cr ) / cr > p.tol ) continue;
      if( r < p.minWl * c / f ) continue;
      pp.cross.add( new double[]{ f, c, m } );
    }
    // regular grid
    pp.grid = new double[res.freqs.length];
    java.util.Arrays.fill( pp.grid, Double.NaN );
    if( pp.cross.size() >= 2 ) {
      double gap = p.maxGapHz;
      if( gap <= 0 ) {
        double sp = ( zc.get( zc.size() - 1 ) - zc.get( 0 ) ) / Math.max( 1, zc.size() - 1 );
        gap = 3 * sp;
      }
      for( int g = 0; g < res.freqs.length; g++ ) {
        double f = res.freqs[g];
        for( int i = 1; i < pp.cross.size(); i++ ) {
          double[] a = pp.cross.get( i - 1 ), b = pp.cross.get( i );
          if( f >= a[0] && f <= b[0] ) {
            if( b[0] - a[0] <= gap ) pp.grid[g] = a[1] + ( f - a[0] ) / ( b[0] - a[0] ) * ( b[1] - a[1] );
            break;
          }
        }
      }
    }
    else if( pp.cross.isEmpty() ) pp.skipped = "longe da referência";
  }

  /** Energy in |t| <= tw of one side (sign +1 causal, -1 acausal) after the phase-matched filter of the Scholte reference */
  private static double pmEnergy( float[] sym, float[] anti, int sign, int nfft, double dt, double r, Ref ref, double tw ) {
    int n = sym.length;
    double df = 1.0 / ( nfft * dt );
    double[] re = new double[nfft], im = new double[nfft];
    re[0] = sym[0];
    for( int l = 1; l < n; l++ ) re[l] = 0.5 * ( sym[l] + sign * anti[l] );
    csClockXcorr.fft( re, im );
    double f0 = Math.max( df, ref.fmin() ), f1 = ref.fmax();
    for( int k = 0; k <= nfft / 2; k++ ) {
      double f = k * df;
      double w = band( f, f0, f1, 0.1 * ( f1 - f0 ) );
      double ph = ( f > 0 ) ? 2 * Math.PI * f * r / ref.at( f ) : 0.0;
      double cr = Math.cos( ph ) * w, ci = Math.sin( ph ) * w;
      double a = re[k], b = im[k];
      re[k] = a * cr - b * ci; im[k] = a * ci + b * cr;
      if( k > 0 && k < nfft / 2 ) { re[nfft - k] = re[k]; im[nfft - k] = -im[k]; }
    }
    im[0] = 0; im[nfft / 2] = 0;
    csClockXcorr.ifft( re, im );
    int iw = (int)Math.round( tw / dt );
    double e = 0;
    for( int j = 0; j <= iw; j++ ) e += re[j] * re[j];
    for( int j = 1; j <= iw; j++ ) e += re[nfft - j] * re[nfft - j];
    return e;
  }

  /** Mean Scholte asymmetry by direction of arrival (12 sectors of 30 deg, centre 15, 45, ...; NaN = no pair).
   *  Each pair counts twice: A at azim + 180 and -A at azim. Only pairs with accepted picks. [0] mean, [1] count */
  public static double[][] asymBySector( Result res ) {
    double[] s = new double[12], c = new double[12];
    for( PairPick pp : res.pairs ) {
      if( Double.isNaN( pp.asym ) || pp.cross.isEmpty() ) continue;
      int k1 = (int)Math.floor( ( ( pp.azim + 180 ) % 360 + 360 ) % 360 / 30 ) % 12, k2 = (int)Math.floor( ( pp.azim % 360 + 360 ) % 360 / 30 ) % 12;
      s[k1] += pp.asym; c[k1]++;
      s[k2] -= pp.asym; c[k2]++;
    }
    double[][] o = new double[2][12];
    for( int k = 0; k < 12; k++ ) { o[0][k] = c[k] > 0 ? s[k] / c[k] : Double.NaN; o[1][k] = c[k]; }
    return o;
  }

  private static double band( double f, double f0, double f1, double w ) {
    if( f < f0 - w || f > f1 + w ) return 0.0;
    if( f < f0 ) return 0.5 - 0.5 * Math.cos( Math.PI * ( f - ( f0 - w ) ) / w );
    if( f > f1 ) return 0.5 + 0.5 * Math.cos( Math.PI * ( f - f1 ) / w );
    return 1.0;
  }

  //------------------------------------------------------------------
  /** picks_pares.txt (every accepted crossing), dispersao_pares.txt (grid table), pares_filtrados.cseis */
  public static void write( File dir, Result res, Params p, File refFile ) throws IOException {
    try( PrintWriter w = new PrintWriter( new File( dir, "picks_pares.txt" ), "UTF-8" ) ) {
      w.println( "# par\tlinha_a\trcv_a\tlinha_b\trcv_b\tdist_m\tazim_graus\tsnr\tfreq_Hz\tc_m_s\tc_ref_m_s\tzero_J0\tr_sobre_lambda" );
      for( PairPick pp : res.pairs ) for( double[] c : pp.cross )
        w.println( String.format( Locale.US, "%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.2f\t%.5f\t%.1f\t%.1f\t%d\t%.2f",
            pp.trc, pp.lineA, pp.rcvA, pp.lineB, pp.rcvB, pp.dist, pp.azim, pp.snr, c[0], c[1], res.ref.at( c[0] ), (int)c[2], pp.dist * c[0] / c[1] ) );
    }
    try( PrintWriter w = new PrintWriter( new File( dir, "dispersao_pares.txt" ), "UTF-8" ) ) {
      w.println( "# velocidade de fase [m/s] de cada par nas frequências da grade (NaN = sem valor); referência: " + refFile );
      w.println( String.format( Locale.US, "# filtro casado: %s (Tw %.1f s), tolerância %.0f%%, r/lambda >= %.2f, SNR >= %.1f",
          p.pmf ? "sim" : "não", p.tw, 100 * p.tol, p.minWl, p.minSnr ) );
      StringBuilder hd = new StringBuilder( "par\tlinha_a\trcv_a\tlinha_b\trcv_b\tx_a\ty_a\tx_b\ty_b\tdist_m\tazim_graus\tsnr\tstatus" );
      for( double f : res.freqs ) hd.append( String.format( Locale.US, "\t%.4f", f ) );
      w.println( hd );
      StringBuilder rr = new StringBuilder( "ref\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\treferencia" );
      for( double f : res.freqs ) rr.append( String.format( Locale.US, "\t%.1f", res.ref.at( f ) ) );
      w.println( rr );
      for( PairPick pp : res.pairs ) {
        StringBuilder b = new StringBuilder( String.format( Locale.US, "%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.1f\t%.1f\t%.2f\t%s",
            pp.trc, pp.lineA, pp.rcvA, pp.lineB, pp.rcvB, pp.ax, pp.ay, pp.bx, pp.by, pp.dist, pp.azim, pp.snr, pp.skipped.isEmpty() ? "ok" : pp.skipped.replace( ' ', '_' ) ) );
        for( int g = 0; g < res.freqs.length; g++ ) {
          double v = pp.grid != null ? pp.grid[g] : Double.NaN;
          b.append( Double.isNaN( v ) ? "\tNaN" : String.format( Locale.US, "\t%.1f", v ) );
        }
        w.println( b );
      }
    }
    if( p.pmf ) {
      double[][] sec = asymBySector( res );
      try( PrintWriter w = new PrintWriter( new File( dir, "assimetria_pares.txt" ), "UTF-8" ) ) {
        w.println( "# Assimetria causal x acausal da onda Scholte: A = (E+ - E-)/(E+ + E-), energia em |t| <= Tw de cada lado" );
        w.println( String.format( Locale.US, "# depois do filtro casado com a referência (Tw %.1f s, banda da referência). A > 0: onda de A para B, chega de azim+180.", p.tw ) );
        w.println( "# Campo difuso: A ~ 0 (necessário, não suficiente). Média por direção de chegada (pares com picks aceitos; cada par conta nos dois sentidos):" );
        for( int k = 0; k < 12; k++ )
          w.println( String.format( Locale.US, "#   chega de %3d-%3d graus: A medio %s  (%d)", 30 * k, 30 * k + 30, Double.isNaN( sec[0][k] ) ? "  NaN" : String.format( Locale.US, "%+.2f", sec[0][k] ), (int)sec[1][k] ) );
        w.println( "par\tlinha_a\trcv_a\tlinha_b\trcv_b\tdist_m\tazim_graus\tsnr\tpicks\tassimetria_scholte" );
        for( PairPick pp : res.pairs )
          w.println( String.format( Locale.US, "%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.2f\t%d\t%s", pp.trc, pp.lineA, pp.rcvA, pp.lineB, pp.rcvB, pp.dist, pp.azim,
              Double.isInfinite( pp.snr ) ? 0.0 : pp.snr, pp.cross.size(), Double.isNaN( pp.asym ) ? "NaN" : String.format( Locale.US, "%.3f", pp.asym ) ) );
      }
      String[][] hd = { { "1", "trcno", "Número do par" }, { "1", "line_a", "Linha A" }, { "1", "rcv_a", "Receptor A" }, { "1", "line_b", "Linha B" }, { "1", "rcv_b", "Receptor B" },
                        { "3", "offset", "Distância A-B [m]" }, { "2", "snr", "SNR" }, { "1", "npick", "Picks aceitos" } };
      try( csTomoXcorr.CSeisWriter w = new csTomoXcorr.CSeisWriter( new File( dir, "pares_filtrados.cseis" ), res.nl + 1, (float)( res.dt * 1000 ), hd ) ) {
        for( PairPick pp : res.pairs ) {
          float[] s = pp.filtered != null ? pp.filtered : new float[res.nl + 1];
          float m = 0f;
          for( float v : s ) m = Math.max( m, Math.abs( v ) );
          float[] o = s.clone();
          if( m > 0 ) for( int i = 0; i < o.length; i++ ) o[i] /= m;
          w.trace( o, pp.trc, pp.lineA, pp.rcvA, pp.lineB, pp.rcvB, pp.dist, Double.isInfinite( pp.snr ) ? 0 : pp.snr, pp.cross.size() );
        }
      }
    }
  }
}
