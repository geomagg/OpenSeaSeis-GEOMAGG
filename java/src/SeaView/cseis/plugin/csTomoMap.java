/* Tomography of ambient-noise Scholte waves over a block of lines: phase-velocity maps c(x, y, f) from the pair
   measurements (2D straight-ray linear tomography of the phase slowness) and Vs(x, y, z) by inverting every cell
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Maps over a subarray of several lines.
 * <p><b>Grid:</b> axes u (principal direction of the nodes, i.e. along the lines) and v (across), origin at the
 * corner of the node extent; square cells of side dx, half a cell of margin around the nodes.
 * <p><b>Tomography</b> (each frequency independently, straight rays between the two nodes): unknown m_k = relative
 * slowness perturbation of cell k about u_ref = 1/c_ref(f). Pair i gives t_i = r_i / c_i = sum_k L_ik u_ref (1 + m_k),
 * L_ik = length of the straight segment inside cell k.
 * Minimized: sum_i ((t_i - t_ref,i - sum_k L_ik u_ref m_k) / (sigma t_i))^2 + sum_k ((Lap m)_k / s)^2 + sum_k (m_k / d)^2,
 * Lap = 4-neighbour Laplacian over the cells that have rays. Only cells crossed by at least one pair are unknowns;
 * cells with fewer than minHits pairs are not shown.
 * <p><b>Checkerboard test:</b> the same rays and regularization applied to synthetic times of a +/- amp checkerboard
 * of blocks of n x n cells, with noise of the assumed data error: where the pattern comes back the coverage resolves features of that size.
 * <p><b>Physics:</b> straight rays are adequate for perturbations of ~10 %; azimuthal anisotropy is not modelled
 * (it would map into the isotropic velocities); each cell's c(f) is inverted as a local 1D medium.
 */
public final class csTomoMap {
  private csTomoMap() {}

  public static final class Params {
    public double dx = 500.0;          // cell side [m]
    public double sigma = 0.03;        // data error (relative)
    public double smooth = 0.02;       // s (relative change of the Laplacian)
    public double damp = 0.10;         // d
    public int minHits = 5;            // pairs per cell and frequency
    public int minFreqs = 4;           // frequencies per cell for the inversion
    public boolean checker = false;    // checkerboard test instead of the data
    public int checkerCells = 4;       // block size [cells]
    public double checkerAmp = 0.05;   // +/- relative velocity
    public boolean checkerNoise = true; // add Gaussian noise of relative size sigma to the synthetic times
  }

  //------------------------------------------------------------------
  public static final class Grid {
    public double ox, oy, ux, uy;      // origin (UTM) and unit vector of the u axis; v axis = (-uy, ux)
    public double dx;
    public int nu, nv;                 // cells along u and v
    public double[] f;
    public double[][] c;               // [cell][freq], NaN = no value
    public int[][] hits;               // [cell][freq]
    public double[] rmsBefore, rmsAfter;
    public int[] nData;
    public double[][] nodes;           // x, y, line, rcv
    public double[] lineSpacing;       // median distance between neighbouring lines [m] (index 0)
    public boolean checker;
    public double[][] cTrue;           // checkerboard: [cell][freq]
    // inversion
    public csScholte.Model[] vs;
    public double[][] cCalc;
    public double[] rmsInv;
    public int n() { return nu * nv; }
    public int cell( int i, int j ) { return j * nu + i; }
    public double uCell( int k ) { return ( k % nu + 0.5 ) * dx; }
    public double vCell( int k ) { return ( k / nu + 0.5 ) * dx; }
    public double[] xy( double u, double v ) { return new double[]{ ox + u * ux - v * uy, oy + u * uy + v * ux }; }
    public double[] uv( double x, double y ) { double a = x - ox, b = y - oy; return new double[]{ a * ux + b * uy, -a * uy + b * ux }; }
    public int cellAt( double x, double y ) {
      double[] q = uv( x, y );
      int i = (int)Math.floor( q[0] / dx ), j = (int)Math.floor( q[1] / dx );
      return ( i < 0 || j < 0 || i >= nu || j >= nv ) ? -1 : cell( i, j );
    }
  }

  public static Grid tomography( csTomoLine.Data d, Params p ) {
    Grid gr = new Grid();
    gr.f = d.f;
    gr.dx = p.dx;
    gr.checker = p.checker;
    //--- nodes and axes
    Map<String,double[]> uniq = new LinkedHashMap<String,double[]>();
    for( int i = 0; i < d.pairs.size(); i++ ) {
      double[] q = d.pairs.get( i );
      int[] id = d.ids.get( i );
      uniq.put( id[0] + "/" + id[1], new double[]{ q[0], q[1], id[0], id[1] } );
      uniq.put( id[2] + "/" + id[3], new double[]{ q[2], q[3], id[2], id[3] } );
    }
    gr.nodes = uniq.values().toArray( new double[0][] );
    double mx = 0, my = 0;
    for( double[] n : gr.nodes ) { mx += n[0]; my += n[1]; }
    mx /= gr.nodes.length; my /= gr.nodes.length;
    // direction of the lines: mean direction of consecutive nodes of the same line (falls back to the principal axis)
    double sxx = 0, syy = 0, sxy = 0;
    Map<Integer,List<double[]>> byLine = new LinkedHashMap<Integer,List<double[]>>();
    for( double[] n : gr.nodes ) byLine.computeIfAbsent( (int)n[2], k -> new ArrayList<double[]>() ).add( n );
    for( List<double[]> l : byLine.values() ) {
      if( l.size() < 2 ) continue;
      double lx = 0, ly = 0;
      for( double[] n : l ) { lx += n[0]; ly += n[1]; }
      lx /= l.size(); ly /= l.size();
      for( double[] n : l ) { double a = n[0] - lx, b = n[1] - ly; sxx += a * a; syy += b * b; sxy += a * b; }
    }
    if( sxx + syy == 0 ) for( double[] n : gr.nodes ) { double a = n[0] - mx, b = n[1] - my; sxx += a * a; syy += b * b; sxy += a * b; }
    double th = 0.5 * Math.atan2( 2 * sxy, sxx - syy );
    double ux = Math.cos( th ), uy = Math.sin( th );
    if( ux < 0 ) { ux = -ux; uy = -uy; }          // u towards the east
    gr.ux = ux; gr.uy = uy;
    double umin = Double.MAX_VALUE, umax = -Double.MAX_VALUE, vmin = Double.MAX_VALUE, vmax = -Double.MAX_VALUE;
    for( double[] n : gr.nodes ) {
      double a = n[0] - mx, b = n[1] - my, u = a * ux + b * uy, v = -a * uy + b * ux;
      umin = Math.min( umin, u ); umax = Math.max( umax, u ); vmin = Math.min( vmin, v ); vmax = Math.max( vmax, v );
    }
    umin -= p.dx / 2; vmin -= p.dx / 2; umax += p.dx / 2; vmax += p.dx / 2;
    gr.nu = Math.max( 1, (int)Math.ceil( ( umax - umin ) / p.dx ) );
    gr.nv = Math.max( 1, (int)Math.ceil( ( vmax - vmin ) / p.dx ) );
    gr.ox = mx + umin * ux - vmin * uy; gr.oy = my + umin * uy + vmin * ux;
    // spacing between lines: median gap of the mean v of each line
    List<Double> lv = new ArrayList<Double>();
    for( List<double[]> l : byLine.values() ) { double s = 0; for( double[] n : l ) s += gr.uv( n[0], n[1] )[1]; lv.add( s / l.size() ); }
    java.util.Collections.sort( lv );
    double[] gaps = new double[Math.max( 0, lv.size() - 1 )];
    for( int i = 1; i < lv.size(); i++ ) gaps[i - 1] = lv.get( i ) - lv.get( i - 1 );
    Arrays.sort( gaps );
    gr.lineSpacing = new double[]{ gaps.length > 0 ? gaps[gaps.length / 2] : 0 };

    int nc = gr.n(), nf = d.f.length, np = d.pairs.size();
    gr.c = new double[nc][nf];
    gr.hits = new int[nc][nf];
    gr.rmsBefore = new double[nf]; gr.rmsAfter = new double[nf]; gr.nData = new int[nf];
    for( double[] row : gr.c ) Arrays.fill( row, Double.NaN );

    //--- ray lengths per cell (sparse)
    int[][] rIdx = new int[np][];
    double[][] rLen = new double[np][];
    for( int i = 0; i < np; i++ ) {
      double[] q = d.pairs.get( i );
      double[] a = gr.uv( q[0], q[1] ), b = gr.uv( q[2], q[3] );
      double len = Math.hypot( b[0] - a[0], b[1] - a[1] );
      if( len <= 0 ) { rIdx[i] = new int[0]; rLen[i] = new double[0]; continue; }
      int ns = Math.max( 1, (int)Math.ceil( len / ( p.dx / 20 ) ) );
      double step = q[4] / ns;                                // true distance
      Map<Integer,Double> acc = new LinkedHashMap<Integer,Double>();
      for( int s = 0; s < ns; s++ ) {
        double t = ( s + 0.5 ) / ns, u = a[0] + t * ( b[0] - a[0] ), v = a[1] + t * ( b[1] - a[1] );
        int ci = Math.min( gr.nu - 1, Math.max( 0, (int)Math.floor( u / p.dx ) ) ), cj = Math.min( gr.nv - 1, Math.max( 0, (int)Math.floor( v / p.dx ) ) );
        acc.merge( gr.cell( ci, cj ), step, Double::sum );
      }
      rIdx[i] = new int[acc.size()]; rLen[i] = new double[acc.size()];
      int j = 0;
      for( Map.Entry<Integer,Double> e : acc.entrySet() ) { rIdx[i][j] = e.getKey(); rLen[i][j] = e.getValue(); j++; }
    }
    //--- checkerboard (relative velocity) -> relative slowness 1/(1+a) - 1
    double[] mTrue = null;
    if( p.checker ) {
      mTrue = new double[nc];
      gr.cTrue = new double[nc][nf];
      int b = Math.max( 1, p.checkerCells );
      for( int k = 0; k < nc; k++ ) {
        int i = k % gr.nu, j = k / gr.nu;
        double sgn = ( ( ( i / b ) + ( j / b ) ) % 2 == 0 ) ? 1 : -1;
        mTrue[k] = 1.0 / ( 1 + sgn * p.checkerAmp ) - 1;
        for( int g = 0; g < nf; g++ ) gr.cTrue[k][g] = d.ref[g] * ( 1 + sgn * p.checkerAmp );
      }
    }
    final double[] mT = mTrue;

    //--- each frequency (in parallel)
    IntStream.range( 0, nf ).parallel().forEach( g -> {
      double uref = 1.0 / d.ref[g];
      List<Integer> use = new ArrayList<Integer>();
      for( int i = 0; i < np; i++ ) if( !Double.isNaN( d.c.get( i )[g] ) && d.pairs.get( i )[4] > 0 && rIdx[i].length > 0 ) use.add( i );
      int nd = use.size();
      gr.nData[g] = nd;
      if( nd < 2 ) return;
      int[] hit = new int[nc];
      for( int i : use ) for( int k : rIdx[i] ) hit[k]++;
      // unknowns: cells with at least one ray
      int[] col = new int[nc];
      Arrays.fill( col, -1 );
      int nu = 0;
      for( int k = 0; k < nc; k++ ) if( hit[k] > 0 ) col[k] = nu++;
      int[] cellOf = new int[nu];
      for( int k = 0; k < nc; k++ ) if( col[k] >= 0 ) cellOf[col[k]] = k;
      double[][] A = new double[nu][nu];
      double[] bb = new double[nu];
      double[] tObs = new double[nd];
      double ss0 = 0;
      for( int ii = 0; ii < nd; ii++ ) {
        int i = use.get( ii );
        double t0 = 0;
        for( int j = 0; j < rIdx[i].length; j++ ) t0 += rLen[i][j] * uref;
        double t;
        if( mT != null ) {
          t = 0;
          for( int j = 0; j < rIdx[i].length; j++ ) t += rLen[i][j] * uref * ( 1 + mT[rIdx[i][j]] );
          if( p.checkerNoise ) t *= 1 + p.sigma * noise( i, g );   // same error as assumed for the data
        }
        else t = d.pairs.get( i )[4] / d.c.get( i )[g];
        tObs[ii] = t;
        double w = 1.0 / ( p.sigma * t ), di = ( t - t0 ) * w;
        ss0 += ( ( t - t0 ) / t ) * ( ( t - t0 ) / t );
        int[] ix = rIdx[i];
        for( int a = 0; a < ix.length; a++ ) {
          int ca = col[ix[a]];
          double ga = rLen[i][a] * uref * w;
          bb[ca] += ga * di;
          for( int b2 = 0; b2 < ix.length; b2++ ) A[ca][col[ix[b2]]] += ga * rLen[i][b2] * uref * w;
        }
      }
      double ws = 1.0 / ( p.smooth * p.smooth ), wd = 1.0 / ( p.damp * p.damp );
      int[][] nb = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
      for( int a = 0; a < nu; a++ ) {          // Laplacian row of cell a over its neighbours with rays
        int k = cellOf[a], i = k % gr.nu, j = k / gr.nu;
        List<Integer> cols = new ArrayList<Integer>();
        for( int[] o : nb ) {
          int i2 = i + o[0], j2 = j + o[1];
          if( i2 < 0 || j2 < 0 || i2 >= gr.nu || j2 >= gr.nv ) continue;
          int c2 = col[gr.cell( i2, j2 )];
          if( c2 >= 0 ) cols.add( c2 );
        }
        if( cols.isEmpty() ) continue;
        int[] id = new int[cols.size() + 1];
        double[] cf = new double[cols.size() + 1];
        id[0] = a; cf[0] = -cols.size();
        for( int q = 0; q < cols.size(); q++ ) { id[q + 1] = cols.get( q ); cf[q + 1] = 1; }
        for( int x = 0; x < id.length; x++ ) for( int y = 0; y < id.length; y++ ) A[id[x]][id[y]] += ws * cf[x] * cf[y];
      }
      for( int a = 0; a < nu; a++ ) A[a][a] += wd;
      double[] m = cholesky( A, bb );
      if( m == null ) m = csTomoLine.solve( A, bb );
      double ss1 = 0;
      for( int ii = 0; ii < nd; ii++ ) {
        int i = use.get( ii );
        double tp = 0;
        for( int j = 0; j < rIdx[i].length; j++ ) tp += rLen[i][j] * uref * ( 1 + m[col[rIdx[i][j]]] );
        ss1 += ( ( tObs[ii] - tp ) / tObs[ii] ) * ( ( tObs[ii] - tp ) / tObs[ii] );
      }
      gr.rmsBefore[g] = Math.sqrt( ss0 / nd );
      gr.rmsAfter[g] = Math.sqrt( ss1 / nd );
      for( int k = 0; k < nc; k++ ) {
        gr.hits[k][g] = hit[k];
        if( hit[k] >= p.minHits && col[k] >= 0 ) gr.c[k][g] = 1.0 / ( uref * ( 1 + m[col[k]] ) );
      }
    } );
    return gr;
  }

  /** Reproducible standard normal number for pair i, frequency g */
  static double noise( int i, int g ) {
    java.util.Random r = new java.util.Random( 1000003L * i + 7919L * g + 12345L );
    return r.nextGaussian();
  }

  /** Cholesky solution of the symmetric positive definite system (A is overwritten); null if not positive definite */
  static double[] cholesky( double[][] A, double[] b ) {
    int n = b.length;
    for( int j = 0; j < n; j++ ) {
      double[] Aj = A[j];
      double s = Aj[j];
      for( int k = 0; k < j; k++ ) s -= Aj[k] * Aj[k];
      if( s <= 0 ) return null;
      double d = Math.sqrt( s );
      Aj[j] = d;
      for( int i = j + 1; i < n; i++ ) {
        double[] Ai = A[i];
        double t = Ai[j];
        for( int k = 0; k < j; k++ ) t -= Ai[k] * Aj[k];
        Ai[j] = t / d;
      }
    }
    double[] y = new double[n];
    for( int i = 0; i < n; i++ ) { double s = b[i]; for( int k = 0; k < i; k++ ) s -= A[i][k] * y[k]; y[i] = s / A[i][i]; }
    double[] x = new double[n];
    for( int i = n - 1; i >= 0; i-- ) { double s = y[i]; for( int k = i + 1; k < n; k++ ) s -= A[k][i] * x[k]; x[i] = s / A[i][i]; }
    return x;
  }

  //------------------------------------------------------------------
  /** Cells that would be inverted (at least minFreqs values) */
  public static int countInvertible( Grid gr, Params p ) {
    int n = 0;
    for( int k = 0; k < gr.n(); k++ ) { int c = 0; for( double v : gr.c[k] ) if( !Double.isNaN( v ) ) c++; if( c >= p.minFreqs ) n++; }
    return n;
  }

  /** Inverts c(f) of every cell with at least minFreqs values; cells in parallel */
  public static void invert( Grid gr, csTomoLine.StartModel start, csInversionVs.Settings s, Params p, csTomoLine.Progress prog, AtomicBoolean stop ) {
    int nc = gr.n();
    gr.vs = new csScholte.Model[nc];
    gr.cCalc = new double[nc][];
    gr.rmsInv = new double[nc];
    Arrays.fill( gr.rmsInv, Double.NaN );
    List<Integer> todo = new ArrayList<Integer>();
    for( int k = 0; k < nc; k++ ) { int c = 0; for( double v : gr.c[k] ) if( !Double.isNaN( v ) ) c++; if( c >= p.minFreqs ) todo.add( k ); }
    int tot = todo.size();
    AtomicInteger done = new AtomicInteger();
    todo.parallelStream().forEach( k -> {
      if( stop != null && stop.get() ) return;
      List<double[]> fc = new ArrayList<double[]>();
      for( int g = 0; g < gr.f.length; g++ ) if( !Double.isNaN( gr.c[k][g] ) ) fc.add( new double[]{ gr.f[g], gr.c[k][g] } );
      double[] f = new double[fc.size()], c = new double[fc.size()];
      for( int i = 0; i < f.length; i++ ) { f[i] = fc.get( i )[0]; c[i] = fc.get( i )[1]; }
      csInversionVs.Result r = csInversionVs.invert( start.model, f, c, s, null, stop );
      if( stop != null && stop.get() ) return;
      gr.vs[k] = r.model;
      gr.rmsInv[k] = r.rms;
      double[] cc = new double[gr.f.length];
      Arrays.fill( cc, Double.NaN );
      int j = 0;
      for( int g = 0; g < gr.f.length; g++ ) if( !Double.isNaN( gr.c[k][g] ) ) cc[g] = r.cCalc[j++];
      gr.cCalc[k] = cc;
      int dn = done.incrementAndGet();
      if( prog != null && !prog.step( dn, tot ) && stop != null ) stop.set( true );
    } );
  }

  //------------------------------------------------------------------
  public static void write( File dir, Grid gr, Params p, csTomoLine.Data d, csTomoLine.StartModel sm ) throws IOException {
    String pre = gr.checker ? "xadrez_" : "";
    try( PrintWriter w = new PrintWriter( new File( dir, pre + "mapa_c.txt" ), "UTF-8" ) ) {
      w.println( "# velocidade de fase c(x, y, f)" + ( gr.checker ? " -- TESTE DO XADREZ (dados sintéticos)" : "" ) + "; dados: " + d.file );
      w.println( String.format( Locale.US, "# células de %.0f m; eixo u (ao longo das linhas) = (%.5f, %.5f), origem UTM (%.2f, %.2f); erro %.1f%%, suavização %.1f%%, amortecimento %.0f%%, mínimo %d pares",
          p.dx, gr.ux, gr.uy, gr.ox, gr.oy, 100 * p.sigma, 100 * p.smooth, 100 * p.damp, p.minHits ) );
      w.println( "celula\tiu\tiv\tu_m\tv_m\tx_utm\ty_utm\tfreq_Hz\tc_m_s\tpares\tc_ref_m_s" + ( gr.checker ? "\tc_verdadeiro_m_s" : "" ) );
      for( int k = 0; k < gr.n(); k++ ) {
        double[] xy = gr.xy( gr.uCell( k ), gr.vCell( k ) );
        for( int g = 0; g < gr.f.length; g++ )
          w.println( String.format( Locale.US, "%d\t%d\t%d\t%.1f\t%.1f\t%.2f\t%.2f\t%.4f\t%s\t%d\t%.1f%s", k + 1, k % gr.nu + 1, k / gr.nu + 1, gr.uCell( k ), gr.vCell( k ), xy[0], xy[1], gr.f[g],
              Double.isNaN( gr.c[k][g] ) ? "NaN" : String.format( Locale.US, "%.1f", gr.c[k][g] ), gr.hits[k][g], d.ref[g],
              gr.checker ? String.format( Locale.US, "\t%.1f", gr.cTrue[k][g] ) : "" ) );
      }
    }
    if( gr.vs == null || gr.checker ) return;
    try( PrintWriter w = new PrintWriter( new File( dir, "mapa_vs.txt" ), "UTF-8" ) ) {
      w.println( "# Vs(x, y, z) (profundidade abaixo do fundo do mar); modelo inicial: " + ( sm != null ? sm.file : "" ) );
      w.println( "celula\tiu\tiv\tx_utm\ty_utm\tcamada\ttopo_m\tbase_m\tVp_m_s\tdensidade\tVs_m_s\trms_pct" );
      for( int k = 0; k < gr.n(); k++ ) {
        csScholte.Model m = gr.vs[k];
        if( m == null ) continue;
        double[] xy = gr.xy( gr.uCell( k ), gr.vCell( k ) );
        double z = 0;
        for( int i = 0; i <= m.n(); i++ ) {
          double h = i < m.n() ? m.h[i] : Double.NaN;
          w.println( String.format( Locale.US, "%d\t%d\t%d\t%.2f\t%.2f\t%s\t%.1f\t%s\t%.1f\t%.1f\t%.1f\t%.2f", k + 1, k % gr.nu + 1, k / gr.nu + 1, xy[0], xy[1],
              i < m.n() ? String.valueOf( i + 1 ) : "semi-espaco", z, i < m.n() ? String.format( Locale.US, "%.1f", z + h ) : "", m.a[i], m.r[i], m.b[i], 100 * gr.rmsInv[k] ) );
          if( i < m.n() ) z += h;
        }
      }
    }
  }

  //------------------------------------------------------------------
  /**
   * SEG-Y (rev 1, IEEE float, big endian) of Vs(x, y, z) for OpendTect and similar: one trace per cell,
   * inline = row across the lines (v), crossline = column along the lines (u), CDP X/Y = UTM of the cell centre
   * (bytes 181/185, scalar -100 at byte 71; also source and group X/Y), inline/crossline at bytes 189/193 (and 9/21).
   * Depth domain: sample interval dz [m] written as if it were ms (dt = dz * 1000), first sample at the sea floor
   * (delay = water depth [m], byte 109), so Z is the depth below the sea surface.
   * mode 0 = Vs [m/s], 1 = Vs / Vs1D - 1 [%], 2 = depth of sensitivity mask (1 above lambda_max/2, 0 below).
   * smooth = true: ln Vs linear in depth between the layer centres (display only; the inversion has fixed
   * layers, so the steps at the layer boundaries are a property of the parameterization, not of the data).
   * Cells without a model are zero traces.
   */
  public static void writeSegy( File f, Grid gr, csTomoLine.StartModel sm, double dz, double zmax, int mode ) throws IOException {
    writeSegy( f, gr, sm, dz, zmax, mode, false );
  }
  public static void writeSegy( File f, Grid gr, csTomoLine.StartModel sm, double dz, double zmax, int mode, boolean smooth ) throws IOException {
    int ns = Math.max( 2, (int)Math.round( zmax / dz ) + 1 );
    int ntr = gr.n();
    double hw = sm.model.hw;
    try( java.io.DataOutputStream o = new java.io.DataOutputStream( new java.io.BufferedOutputStream( new java.io.FileOutputStream( f ), 1 << 20 ) ) ) {
      //--- textual header: 40 lines of 80 characters, EBCDIC
      String[] txt = {
        "SEISMIC: Vs(x,y,z) from ambient-noise Scholte tomography (SeaView, GeoMagg SeaSeis)",
        "VALUES: " + ( mode == 0 ? "Vs [m/s]" : mode == 1 ? "Vs / Vs1D - 1 [%]" : "sensitivity mask: 1 above lambda_max/2, 0 below" ),
        "DOMAIN: DEPTH below sea surface. Sample interval in header = dz*1000 (read as m)",
        String.format( Locale.US, "DZ %.1f m, %d samples, first sample at sea floor %.1f m (delay byte 109)", dz, ns, hw ),
        String.format( Locale.US, "GRID: %d inlines (across lines) x %d crosslines (along lines), cell %.0f m", gr.nv, gr.nu, gr.dx ),
        "INLINE bytes 189 and 9, CROSSLINE bytes 193 and 21, CDP X/Y bytes 181/185",
        "COORD SCALAR -100 (byte 71): X, Y in cm; UTM of the cell centres",
        String.format( Locale.US, "AXIS u along lines (%.6f, %.6f), origin UTM (%.2f, %.2f)", gr.ux, gr.uy, gr.ox, gr.oy ),
        "WATER DEPTH constant from the start model; cells without data = zero traces",
        smooth ? "VERTICAL: ln Vs interpolated linearly between layer centres (display only)" : "VERTICAL: constant Vs in each layer of the inversion (steps)",
        "START MODEL: " + ( sm.file != null ? sm.file.getName() : "" ),
        "FORMAT: SEG-Y rev 1, IEEE float 4 bytes (code 5), big endian" };
      byte[] th = new byte[3200];
      java.util.Arrays.fill( th, (byte)0x40 );   // EBCDIC blank
      for( int l = 0; l < 40; l++ ) {
        String line = String.format( "C%2d ", l + 1 ) + ( l < txt.length ? txt[l] : "" );
        if( l == 39 ) line = "C40 END TEXTUAL HEADER";
        byte[] e = ebcdic( line.length() > 80 ? line.substring( 0, 80 ) : line );
        System.arraycopy( e, 0, th, l * 80, e.length );
      }
      o.write( th );
      //--- binary header
      java.nio.ByteBuffer b = java.nio.ByteBuffer.allocate( 400 ).order( java.nio.ByteOrder.BIG_ENDIAN );
      b.putInt( 0, 1 ); b.putInt( 4, 1 ); b.putInt( 8, 1 );
      b.putShort( 12, (short)1 );                           // traces per ensemble
      b.putShort( 16, (short)Math.min( 32767, Math.round( dz * 1000 ) ) );
      b.putShort( 18, (short)Math.min( 32767, Math.round( dz * 1000 ) ) );
      b.putShort( 20, (short)ns ); b.putShort( 22, (short)ns );
      b.putShort( 24, (short)5 );                           // IEEE float
      b.putShort( 26, (short)1 );                           // ensemble fold
      b.putShort( 28, (short)4 );                           // sorting: horizontally stacked
      b.putShort( 54, (short)1 );                           // metres
      b.putShort( 300, (short)0x0100 );                     // rev 1
      b.putShort( 302, (short)1 );                          // fixed trace length
      o.write( b.array() );
      //--- traces: inline by inline
      int t = 0;
      for( int j = 0; j < gr.nv; j++ ) for( int i = 0; i < gr.nu; i++ ) {
        int k = gr.cell( i, j );
        t++;
        double[] xy = gr.xy( gr.uCell( k ), gr.vCell( k ) );
        int X = (int)Math.round( xy[0] * 100 ), Y = (int)Math.round( xy[1] * 100 );
        java.nio.ByteBuffer h = java.nio.ByteBuffer.allocate( 240 ).order( java.nio.ByteOrder.BIG_ENDIAN );
        h.putInt( 0, t ); h.putInt( 4, t );
        h.putInt( 8, j + 1 );                               // field record = inline
        h.putInt( 12, i + 1 );
        h.putInt( 20, i + 1 );                              // CDP = crossline
        h.putInt( 24, 1 );
        h.putShort( 28, (short)1 );                         // trace id: seismic
        h.putShort( 68, (short)-100 );                      // elevation scalar
        h.putShort( 70, (short)-100 );                      // coordinate scalar
        h.putInt( 72, X ); h.putInt( 76, Y ); h.putInt( 80, X ); h.putInt( 84, Y );
        h.putShort( 88, (short)1 );                         // coordinate units: length
        h.putShort( 108, (short)Math.min( 32767, Math.round( hw ) ) );   // delay = sea floor depth
        h.putShort( 114, (short)ns );
        h.putShort( 116, (short)Math.min( 32767, Math.round( dz * 1000 ) ) );
        h.putInt( 180, X ); h.putInt( 184, Y );
        h.putInt( 188, j + 1 ); h.putInt( 192, i + 1 );
        o.write( h.array() );
        csScholte.Model m = gr.vs != null ? gr.vs[k] : null;
        double zs = 0;
        if( m != null ) { double l = 0; for( int g = 0; g < gr.f.length; g++ ) if( !Double.isNaN( gr.c[k][g] ) ) l = Math.max( l, gr.c[k][g] / gr.f[g] ); zs = l / 2; }
        for( int s2 = 0; s2 < ns; s2++ ) {
          float v = 0f;
          if( m != null ) {
            double z = s2 * dz;
            double vs = vsAt( m, z, smooth );
            v = (float)( mode == 0 ? vs : mode == 1 ? 100 * ( vs / vsAt( sm.model, z, smooth ) - 1 ) : ( z <= zs ? 1 : 0 ) );
          }
          o.writeFloat( v );
        }
      }
    }
  }
  static double vsAt( csScholte.Model m, double z ) {
    double zz = 0;
    for( int i = 0; i < m.n(); i++ ) { if( z < zz + m.h[i] ) return m.b[i]; zz += m.h[i]; }
    return m.b[m.n()];
  }
  /**
   * smooth = false: the layered value. smooth = true: ln Vs linear in z between the nodes at the layer centres;
   * the half-space node is half a thickness of the last layer below its top; constant above the first node and
   * below the last one.
   */
  static double vsAt( csScholte.Model m, double z, boolean smooth ) {
    int n = m.n();
    if( !smooth || n == 0 ) return vsAt( m, z );
    double[] zn = new double[n + 1], ln = new double[n + 1];
    double zz = 0;
    for( int i = 0; i < n; i++ ) { zn[i] = zz + 0.5 * m.h[i]; ln[i] = Math.log( m.b[i] ); zz += m.h[i]; }
    zn[n] = zz + 0.5 * m.h[n - 1]; ln[n] = Math.log( m.b[n] );
    if( z <= zn[0] ) return m.b[0];
    for( int i = 0; i < n; i++ ) {
      if( z <= zn[i + 1] ) { double w = ( z - zn[i] ) / ( zn[i + 1] - zn[i] ); return Math.exp( ( 1 - w ) * ln[i] + w * ln[i + 1] ); }
    }
    return m.b[n];
  }
  private static byte[] ebcdic( String s ) {
    try { return s.getBytes( "Cp1047" ); }
    catch( java.io.UnsupportedEncodingException e ) { return s.getBytes( java.nio.charset.StandardCharsets.US_ASCII ); }
  }
}
