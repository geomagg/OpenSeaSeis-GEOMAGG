/* Tomography of ambient-noise Scholte waves along one line: phase velocity c(x, f) from the pair
   measurements (1D linear tomography of the phase slowness) and Vs(x, z) by inverting every cell
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.IntStream;

/**
 * Section along a line of nodes.
 * <p><b>Axis:</b> the node positions are projected on their principal direction; x = 0 at the node of the
 * lowest line/receiver, x growing towards the other end.
 * <p><b>Tomography</b> (each frequency independently): the line is divided in cells of width dx; the unknown is the
 * relative slowness perturbation m_k = (u_k - u_ref)/u_ref, u_ref = 1/c_ref(f). Pair i (between x_a and x_b, distance r)
 * gives the phase time t_i = r / c_i = sum_k L_ik u_k, L_ik = length of the pair inside cell k (scaled so that the sum is r).
 * Minimized: sum_i ( (t_i - t_ref,i - sum_k L_ik u_ref m_k) / (sigma t_i) )^2 + sum_k ( (D2 m)_k / s )^2 + sum_k ( m_k / d )^2
 * with sigma = data error (relative), s = smoothness (relative change of the curvature between neighbouring cells)
 * and d = damping (expected size of the perturbation). Cells crossed by fewer than minHits pairs have no value.
 * <p><b>Inversion:</b> c(f) of each cell is inverted for Vs (Vp, density and layering of the starting model fixed),
 * with {@link csInversionVs}, starting from the 1D model of the line.
 */
public final class csTomoLine {
  private csTomoLine() {}

  public static final class Params {
    public double dx = 500.0;          // cell width [m]
    public double sigma = 0.03;        // data error (relative)
    public double smooth = 0.01;       // s
    public double damp = 0.10;         // d
    public int minHits = 5;            // pairs per cell and frequency
    public int minFreqs = 4;           // frequencies per cell for the inversion
  }

  /** Pairs and frequencies read from dispersao_pares(_qc).txt */
  public static final class Data {
    public double[] f, ref;
    public List<double[]> pairs = new ArrayList<double[]>();   // xa, ya, xb, yb, dist
    public List<double[]> c = new ArrayList<double[]>();       // c per frequency (NaN = none)
    public List<int[]> ids = new ArrayList<int[]>();           // line_a, rcv_a, line_b, rcv_b
    public File file;
  }

  public static Data readPairs( File dir ) throws IOException {
    File f = new File( dir, "dispersao_pares_qc.txt" );
    if( !f.isFile() ) f = new File( dir, "dispersao_pares.txt" );
    if( !f.isFile() ) throw new IOException( "Não encontrei dispersao_pares_qc.txt nem dispersao_pares.txt em " + dir );
    Data d = new Data();
    d.file = f;
    try( BufferedReader r = Files.newBufferedReader( f.toPath(), StandardCharsets.UTF_8 ) ) {
      String s;
      while( ( s = r.readLine() ) != null ) {
        if( s.startsWith( "#" ) || s.trim().isEmpty() ) continue;
        String[] t = s.split( "\t" );
        if( t[0].equals( "par" ) ) { d.f = new double[t.length - 13]; for( int i = 13; i < t.length; i++ ) d.f[i - 13] = Double.parseDouble( t[i] ); continue; }
        double[] v = new double[d.f.length];
        for( int i = 0; i < v.length; i++ ) v[i] = ( 13 + i < t.length ) ? parse( t[13 + i] ) : Double.NaN;
        if( t[0].equals( "ref" ) ) { d.ref = v; continue; }
        String st = t[12];
        if( st.equals( "descartado" ) ) continue;
        d.pairs.add( new double[]{ parse( t[5] ), parse( t[6] ), parse( t[7] ), parse( t[8] ), parse( t[9] ) } );
        d.ids.add( new int[]{ Integer.parseInt( t[1] ), Integer.parseInt( t[2] ), Integer.parseInt( t[3] ), Integer.parseInt( t[4] ) } );
        d.c.add( v );
      }
    }
    if( d.ref == null ) throw new IOException( "Arquivo sem a linha da referência: " + f );
    return d;
  }
  private static double parse( String s ) { try { return Double.parseDouble( s ); } catch( Exception e ) { return Double.NaN; } }

  /** Starting model: the CSV saved by the Vs inversion window (water, layers, Vp, density, inverted Vs) */
  public static final class StartModel { public csScholte.Model model; public double alpha = 0.1; public double[] fPick, cPick; public File file; }

  public static StartModel readModel( File f ) throws IOException {
    List<double[]> rows = new ArrayList<double[]>();
    double[] hs = null;
    double hw = Double.NaN, aw = 1500, rw = 1030, alpha = 0.1;
    List<double[]> picks = new ArrayList<double[]>();
    boolean inModel = false, inCurve = false;
    try( BufferedReader r = Files.newBufferedReader( f.toPath(), StandardCharsets.UTF_8 ) ) {
      String s;
      Pattern pw = Pattern.compile( "l.mina d.água ([0-9.]+) m, Vp água ([0-9.]+) m/s, . água ([0-9.]+)" ), pa = Pattern.compile( "suaviza..o ([0-9.]+)" );
      while( ( s = r.readLine() ) != null ) {
        s = s.trim();
        if( s.startsWith( "#" ) ) {
          Matcher m = pw.matcher( s );
          if( m.find() ) { hw = Double.parseDouble( m.group( 1 ) ); aw = Double.parseDouble( m.group( 2 ) ); rw = Double.parseDouble( m.group( 3 ) ); }
          Matcher m2 = pa.matcher( s );
          if( m2.find() ) alpha = Double.parseDouble( m2.group( 1 ) );
          continue;
        }
        if( s.isEmpty() ) { inModel = false; inCurve = false; continue; }
        String[] t = s.split( "," );
        if( t[0].equals( "camada" ) ) { inModel = true; continue; }
        if( t[0].startsWith( "frequencia" ) ) { inCurve = true; continue; }
        if( inModel ) {
          if( t[0].startsWith( "semi" ) ) hs = new double[]{ parse( t[4] ), parse( t[5] ), parse( t[7] ) };
          else rows.add( new double[]{ parse( t[3] ), parse( t[4] ), parse( t[5] ), parse( t[7] ) } );
        }
        else if( inCurve && t.length >= 2 ) picks.add( new double[]{ parse( t[0] ), parse( t[1] ) } );
      }
    }
    if( rows.isEmpty() || hs == null || Double.isNaN( hw ) )
      throw new IOException( "O arquivo não parece um CSV da Inversão de Vs (Dispersão f-c > Inverter Vs > Salvar CSV): " + f );
    csScholte.Model m = new csScholte.Model();
    int n = rows.size();
    m.hw = hw; m.aw = aw; m.rw = rw;
    m.h = new double[n]; m.a = new double[n + 1]; m.b = new double[n + 1]; m.r = new double[n + 1];
    for( int i = 0; i < n; i++ ) { double[] q = rows.get( i ); m.h[i] = q[0]; m.a[i] = q[1]; m.r[i] = q[2]; m.b[i] = q[3]; }
    m.a[n] = hs[0]; m.r[n] = hs[1]; m.b[n] = hs[2];
    StartModel sm = new StartModel();
    sm.model = m; sm.alpha = alpha; sm.file = f;
    sm.fPick = new double[picks.size()]; sm.cPick = new double[picks.size()];
    for( int i = 0; i < picks.size(); i++ ) { sm.fPick[i] = picks.get( i )[0]; sm.cPick[i] = picks.get( i )[1]; }
    return sm;
  }

  //------------------------------------------------------------------
  public static final class Section {
    public double ox, oy, ux, uy;        // origin and unit vector of the axis
    public double xmin, xmax, maxOff;    // extent along the axis [m], largest distance of a node from the axis
    public double dx;
    public int nc;                       // cells
    public double[] f;
    public double[][] c;                 // [cell][freq], NaN = no value
    public int[][] hits;                 // [cell][freq]
    public double[] rmsBefore, rmsAfter; // [freq] relative residual RMS of the pair times: reference / tomography
    public int[] nData;                  // [freq]
    public double[] nodeS;               // positions of the nodes on the axis
    public String[] nodeLabel;
    // inversion
    public csScholte.Model[] vs;         // [cell], null = not inverted
    public double[][] cCalc;             // [cell][freq]
    public double[] rmsInv;
    public double xCell( int k ) { return xmin + ( k + 0.5 ) * dx; }
    public double[] xy( double s ) { return new double[]{ ox + s * ux, oy + s * uy }; }
  }

  public static Section tomography( Data d, Params p ) {
    Section sec = new Section();
    sec.f = d.f;
    sec.dx = p.dx;
    //--- axis: principal direction of the node positions
    List<double[]> nodes = new ArrayList<double[]>();
    List<String> labels = new ArrayList<String>();
    java.util.Map<String,double[]> uniq = new java.util.LinkedHashMap<String,double[]>();
    for( int i = 0; i < d.pairs.size(); i++ ) {
      double[] q = d.pairs.get( i );
      int[] id = d.ids.get( i );
      uniq.put( id[0] + "/" + id[1], new double[]{ q[0], q[1], id[0], id[1] } );
      uniq.put( id[2] + "/" + id[3], new double[]{ q[2], q[3], id[2], id[3] } );
    }
    for( java.util.Map.Entry<String,double[]> e : uniq.entrySet() ) { nodes.add( e.getValue() ); labels.add( e.getKey() ); }
    double mx = 0, my = 0;
    for( double[] n : nodes ) { mx += n[0]; my += n[1]; }
    mx /= nodes.size(); my /= nodes.size();
    double sxx = 0, syy = 0, sxy = 0;
    for( double[] n : nodes ) { double a = n[0] - mx, b = n[1] - my; sxx += a * a; syy += b * b; sxy += a * b; }
    double th = 0.5 * Math.atan2( 2 * sxy, sxx - syy );
    double ux = Math.cos( th ), uy = Math.sin( th );
    // x = 0 at the first node (lowest line, then receiver)
    double[] first = null;
    for( double[] n : nodes ) if( first == null || n[2] < first[2] || ( n[2] == first[2] && n[3] < first[3] ) ) first = n;
    double s0 = ( first[0] - mx ) * ux + ( first[1] - my ) * uy, sAvg = 0;
    for( double[] n : nodes ) sAvg += ( n[0] - mx ) * ux + ( n[1] - my ) * uy;
    if( s0 > 0 ) { ux = -ux; uy = -uy; }
    sec.ux = ux; sec.uy = uy; sec.ox = mx; sec.oy = my;
    sec.nodeS = new double[nodes.size()];
    sec.nodeLabel = labels.toArray( new String[0] );
    double smin = Double.MAX_VALUE, smax = -Double.MAX_VALUE, off = 0;
    for( int i = 0; i < nodes.size(); i++ ) {
      double[] n = nodes.get( i );
      double s = ( n[0] - mx ) * ux + ( n[1] - my ) * uy;
      off = Math.max( off, Math.abs( -( n[0] - mx ) * uy + ( n[1] - my ) * ux ) );
      sec.nodeS[i] = s;
      smin = Math.min( smin, s ); smax = Math.max( smax, s );
    }
    // origin at the first node
    double sf = ( first[0] - mx ) * ux + ( first[1] - my ) * uy;
    sec.ox = mx + sf * ux; sec.oy = my + sf * uy;
    for( int i = 0; i < sec.nodeS.length; i++ ) sec.nodeS[i] -= sf;
    smin -= sf; smax -= sf;
    sec.maxOff = off;
    sec.xmin = smin - p.dx / 2; sec.xmax = smax + p.dx / 2;
    int nc = Math.max( 1, (int)Math.ceil( ( sec.xmax - sec.xmin ) / p.dx ) );
    sec.xmax = sec.xmin + nc * p.dx;
    sec.nc = nc;
    int nf = d.f.length;
    sec.c = new double[nc][nf];
    sec.hits = new int[nc][nf];
    sec.rmsBefore = new double[nf]; sec.rmsAfter = new double[nf]; sec.nData = new int[nf];
    for( double[] row : sec.c ) Arrays.fill( row, Double.NaN );

    //--- geometry of every pair on the axis
    int np = d.pairs.size();
    double[][] L = new double[np][nc];
    for( int i = 0; i < np; i++ ) {
      double[] q = d.pairs.get( i );
      double sa = ( q[0] - sec.ox ) * ux + ( q[1] - sec.oy ) * uy, sb = ( q[2] - sec.ox ) * ux + ( q[3] - sec.oy ) * uy;
      double lo = Math.min( sa, sb ), hi = Math.max( sa, sb ), len = hi - lo;
      if( len <= 0 ) continue;
      double scale = q[4] / len;               // true distance / projected
      for( int k = 0; k < nc; k++ ) {
        double c0 = sec.xmin + k * p.dx, c1 = c0 + p.dx;
        double ov = Math.min( hi, c1 ) - Math.max( lo, c0 );
        if( ov > 0 ) L[i][k] = ov * scale;
      }
    }

    //--- each frequency
    for( int g = 0; g < nf; g++ ) {
      double uref = 1.0 / d.ref[g];
      List<Integer> use = new ArrayList<Integer>();
      for( int i = 0; i < np; i++ ) if( !Double.isNaN( d.c.get( i )[g] ) && d.pairs.get( i )[4] > 0 ) use.add( i );
      int nd = use.size();
      sec.nData[g] = nd;
      if( nd < 2 ) continue;
      int[] hit = new int[nc];
      for( int i : use ) for( int k = 0; k < nc; k++ ) if( L[i][k] > 0 ) hit[k]++;
      // normal equations A = G'G + R, b = G'd   (rows scaled by 1/(sigma t_i))
      double[][] A = new double[nc][nc];
      double[] b = new double[nc];
      double ss0 = 0;
      for( int i : use ) {
        double t = d.pairs.get( i )[4] / d.c.get( i )[g], t0 = 0;
        for( int k = 0; k < nc; k++ ) t0 += L[i][k] * uref;
        double w = 1.0 / ( p.sigma * t );
        double[] gi = new double[nc];
        for( int k = 0; k < nc; k++ ) gi[k] = L[i][k] * uref * w;
        double di = ( t - t0 ) * w;
        ss0 += ( ( t - t0 ) / t ) * ( ( t - t0 ) / t );
        for( int k = 0; k < nc; k++ ) {
          if( gi[k] == 0 ) continue;
          b[k] += gi[k] * di;
          for( int j = 0; j < nc; j++ ) A[k][j] += gi[k] * gi[j];
        }
      }
      double ws = 1.0 / ( p.smooth * p.smooth ), wd = 1.0 / ( p.damp * p.damp );
      for( int k = 1; k < nc - 1; k++ ) {       // second differences
        int[] id = { k - 1, k, k + 1 };
        double[] cf = { 1, -2, 1 };
        for( int a = 0; a < 3; a++ ) for( int bb = 0; bb < 3; bb++ ) A[id[a]][id[bb]] += ws * cf[a] * cf[bb];
      }
      for( int k = 0; k < nc; k++ ) A[k][k] += wd;
      double[] m = solve( A, b );
      double ss1 = 0;
      for( int i : use ) {
        double t = d.pairs.get( i )[4] / d.c.get( i )[g], tp = 0;
        for( int k = 0; k < nc; k++ ) tp += L[i][k] * uref * ( 1 + m[k] );
        ss1 += ( ( t - tp ) / t ) * ( ( t - tp ) / t );
      }
      sec.rmsBefore[g] = Math.sqrt( ss0 / nd );
      sec.rmsAfter[g] = Math.sqrt( ss1 / nd );
      for( int k = 0; k < nc; k++ ) {
        sec.hits[k][g] = hit[k];
        if( hit[k] >= p.minHits ) sec.c[k][g] = 1.0 / ( uref * ( 1 + m[k] ) );
      }
    }
    return sec;
  }

  /** Gaussian elimination with partial pivoting (A is changed) */
  static double[] solve( double[][] A, double[] b ) {
    int n = b.length;
    double[] x = b.clone();
    for( int c = 0; c < n; c++ ) {
      int piv = c;
      for( int r = c + 1; r < n; r++ ) if( Math.abs( A[r][c] ) > Math.abs( A[piv][c] ) ) piv = r;
      double[] t = A[c]; A[c] = A[piv]; A[piv] = t;
      double tv = x[c]; x[c] = x[piv]; x[piv] = tv;
      double d = A[c][c];
      if( Math.abs( d ) < 1e-30 ) continue;
      for( int r = c + 1; r < n; r++ ) {
        double fct = A[r][c] / d;
        if( fct == 0 ) continue;
        for( int k = c; k < n; k++ ) A[r][k] -= fct * A[c][k];
        x[r] -= fct * x[c];
      }
    }
    for( int c = n - 1; c >= 0; c-- ) {
      double s = x[c];
      for( int k = c + 1; k < n; k++ ) s -= A[c][k] * x[k];
      x[c] = Math.abs( A[c][c] ) < 1e-30 ? 0 : s / A[c][c];
    }
    return x;
  }

  //------------------------------------------------------------------
  public interface Progress { boolean step( int done, int total ); }

  /** Inverts c(f) of every cell with at least minFreqs values; cells in parallel */
  public static void invert( Section sec, StartModel start, csInversionVs.Settings s, Params p, Progress prog, AtomicBoolean stop ) {
    int nc = sec.nc;
    sec.vs = new csScholte.Model[nc];
    sec.cCalc = new double[nc][];
    sec.rmsInv = new double[nc];
    Arrays.fill( sec.rmsInv, Double.NaN );
    AtomicInteger done = new AtomicInteger();
    IntStream.range( 0, nc ).parallel().forEach( k -> {
      if( stop != null && stop.get() ) return;
      List<double[]> fc = new ArrayList<double[]>();
      for( int g = 0; g < sec.f.length; g++ ) if( !Double.isNaN( sec.c[k][g] ) ) fc.add( new double[]{ sec.f[g], sec.c[k][g] } );
      if( fc.size() >= p.minFreqs ) {
        double[] f = new double[fc.size()], c = new double[fc.size()];
        for( int i = 0; i < f.length; i++ ) { f[i] = fc.get( i )[0]; c[i] = fc.get( i )[1]; }
        csInversionVs.Result r = csInversionVs.invert( start.model, f, c, s, null, stop );
        sec.vs[k] = r.model;
        sec.rmsInv[k] = r.rms;
        sec.cCalc[k] = new double[sec.f.length];
        Arrays.fill( sec.cCalc[k], Double.NaN );
        int j = 0;
        for( int g = 0; g < sec.f.length; g++ ) if( !Double.isNaN( sec.c[k][g] ) ) sec.cCalc[k][g] = r.cCalc[j++];
      }
      int dn = done.incrementAndGet();
      if( prog != null && !prog.step( dn, nc ) && stop != null ) stop.set( true );
    } );
  }

  //------------------------------------------------------------------
  public static void write( File dir, Section sec, Params p, Data d, StartModel sm ) throws IOException {
    try( PrintWriter w = new PrintWriter( new File( dir, "secao_c.txt" ), "UTF-8" ) ) {
      w.println( "# velocidade de fase c(x, f) ao longo da linha; dados: " + d.file );
      w.println( String.format( Locale.US, "# células de %.0f m; erro %.1f%%, suavização %.1f%%, amortecimento %.0f%%, mínimo %d pares por célula",
          p.dx, 100 * p.sigma, 100 * p.smooth, 100 * p.damp, p.minHits ) );
      w.println( "celula\tx_m\tx_utm\ty_utm\tfreq_Hz\tc_m_s\tpares\tc_ref_m_s" );
      for( int k = 0; k < sec.nc; k++ ) {
        double[] xy = sec.xy( sec.xCell( k ) );
        for( int g = 0; g < sec.f.length; g++ )
          w.println( String.format( Locale.US, "%d\t%.1f\t%.2f\t%.2f\t%.4f\t%s\t%d\t%.1f", k + 1, sec.xCell( k ), xy[0], xy[1], sec.f[g],
              Double.isNaN( sec.c[k][g] ) ? "NaN" : String.format( Locale.US, "%.1f", sec.c[k][g] ), sec.hits[k][g], d.ref[g] ) );
      }
    }
    if( sec.vs == null ) return;
    try( PrintWriter w = new PrintWriter( new File( dir, "secao_vs.txt" ), "UTF-8" ) ) {
      w.println( "# Vs(x, z) ao longo da linha (profundidade abaixo do fundo do mar); modelo inicial: " + ( sm != null ? sm.file : "" ) );
      w.println( "celula\tx_m\tx_utm\ty_utm\tcamada\ttopo_m\tbase_m\tVp_m_s\tdensidade\tVs_m_s\trms_pct" );
      for( int k = 0; k < sec.nc; k++ ) {
        csScholte.Model m = sec.vs[k];
        if( m == null ) continue;
        double[] xy = sec.xy( sec.xCell( k ) );
        double z = 0;
        for( int i = 0; i <= m.n(); i++ ) {
          double h = i < m.n() ? m.h[i] : Double.NaN;
          w.println( String.format( Locale.US, "%d\t%.1f\t%.2f\t%.2f\t%s\t%.1f\t%s\t%.1f\t%.1f\t%.1f\t%.2f", k + 1, sec.xCell( k ), xy[0], xy[1],
              i < m.n() ? String.valueOf( i + 1 ) : "semi-espaco", z, i < m.n() ? String.format( Locale.US, "%.1f", z + h ) : "", m.a[i], m.r[i], m.b[i], 100 * sec.rmsInv[k] ) );
          if( i < m.n() ) z += h;
        }
      }
    }
  }
}
