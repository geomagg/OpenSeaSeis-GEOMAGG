/* Tomography of ambient-noise Scholte waves: cross-correlation of all node pairs of a subarray and
   the offset-binned supergather.   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import cseis.jni.csNativeSeismicReader;
import cseis.seis.csSeismicTrace;
import java.io.BufferedOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintWriter;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Cross-correlation of every pair of nodes of a subarray (ambient-noise interferometry) and the supergather.
 * <p>
 * The traces of all lines are assumed to start at the same time (time_samp1 is 0 in the line files);
 * only the samples common to all nodes are used (the shortest trace). Per node and per stacking window:
 * demean, taper, band-pass, temporal normalization, spectral whitening (same pre-processing as the
 * Interferometria plugin). Only the spectrum inside the band is kept, so memory is small.
 * Pair A-B (A before B in the subarray): C(tau) = IFFT( sum_w conj(A_w) B_w ); tau &gt; 0: B lags A
 * (wave travelling from A to B). Output per pair: the two sides (lag -maxlag..+maxlag) and the sum of
 * both sides C(tau)+C(-tau) (lag 0..maxlag), each normalized to max = 1.
 * <p>
 * QC per pair, in the signal window d/cmax - pad .. d/cmin + pad of the summed correlation:
 * SNR = max |C| in the window / rms of C after the window; asymmetry A = (E+ - E-)/(E+ + E-).
 * <p>
 * Supergather: the summed correlations stacked (mean) in offset classes of width dx; every class from
 * 0 to the largest distance is a trace (fold 0 = zero trace), so the offset sampling is regular for FK.
 */
public final class csTomoXcorr {
  private csTomoXcorr() {}

  public static final class Params {
    public double t0 = 0.0, t1 = 0.0;           // part of the data [s]; t1 <= 0: to the end
    public double winLen = 600.0;               // stacking window [s]
    public double overlap = 0.0;                // [%]
    public double fmin = 0.05, fmax = 1.5;      // [Hz]
    public int    tempNorm = 1;                 // 0 none, 1 one-bit, 2 running absolute mean
    public double ramWin = 5.0;                 // running absolute mean window [s]
    public boolean whiten = true;
    public double maxLag = 0.0;                 // [s]; <= 0: automatic (largest distance / 200 m/s + 10 s)
    public double dx = 100.0;                   // offset class of the supergather [m]
    public double dmin = 0.0;                   // pairs closer than this are not used in the supergather [m]
    public boolean fillGaps = true;             // empty offset classes between two filled ones: linear interpolation
    public double maxGap = 600.0;               // ... only if the filled classes are at most this far apart [m]
    public int minFold = 3;                     // classes with fewer pairs are treated as empty (a stack of 1-2 pairs is single-pair noise)
    public double qcCmin = 200.0, qcCmax = 5000.0, qcPad = 3.0;   // signal window of the QC
  }

  public static final class Pair {
    public int a, b;                 // indices into the node list
    public double dist, azim;        // [m], azimuth A->B [deg, clockwise from north (y)]
    public float[] two, sym;
    public double snr, asym;
    public int nwin;                 // windows where both nodes have data
  }

  public static final class Result {
    public List<csTomo.Node> nodes;
    public List<Pair> pairs = new ArrayList<Pair>();
    public double dt;                // [s]
    public int nl;                   // max lag [samples]
    public int nWindows, winSamples, hopSamples, nsUsed;
    public float[][] superTraces;
    public int[] fold;
    public boolean[] interp;         // class filled by interpolation
    public double dx;
    public List<String> warnings = new ArrayList<String>();
  }

  public interface Progress { boolean step( String what, int done, int total ); }   // false = stop

  //------------------------------------------------------------------
  public static Result run( List<csTomo.Node> nodes, Params p, Progress prog ) throws Exception {
    int n = nodes.size();
    if( n < 2 ) throw new Exception( "O subarranjo precisa de pelo menos 2 nodes" );
    Result r = new Result();
    r.nodes = nodes;
    r.dx = p.dx;

    //--- sample interval and common length
    double dt = -1;
    int nsMin = Integer.MAX_VALUE, nsMax = 0;
    for( csTomo.Node nd : nodes ) {
      csNativeSeismicReader rd = new csNativeSeismicReader( nd.file.getPath() );
      try {
        double d = rd.sampleInt() / 1000.0;
        if( dt < 0 ) dt = d;
        else if( Math.abs( d - dt ) > 1e-9 ) throw new Exception( "Intervalos de amostragem diferentes: " + nd.file.getName() );
        nsMin = Math.min( nsMin, rd.numSamples() );
        nsMax = Math.max( nsMax, rd.numSamples() );
      }
      finally { rd.closeFile(); }
    }
    if( nsMax != nsMin ) r.warnings.add( String.format( Locale.US, "Os traços têm durações diferentes (%.2f a %.2f h): usado só o trecho comum desde o início (%.2f h). Confira se as linhas começam no mesmo instante.",
        nsMin * dt / 3600, nsMax * dt / 3600, nsMin * dt / 3600 ) );
    int i0 = (int)Math.max( 0, Math.round( p.t0 / dt ) );
    int i1 = ( p.t1 > 0 ) ? (int)Math.min( nsMin, Math.round( p.t1 / dt ) ) : nsMin;
    if( i1 - i0 < 10 ) throw new Exception( "Trecho de tempo vazio" );
    int ns = i1 - i0;
    r.dt = dt; r.nsUsed = ns;

    //--- geometry
    double dmax = 0;
    for( int i = 0; i < n; i++ ) for( int j = i + 1; j < n; j++ ) {
      csTomo.Node a = nodes.get( i ), b = nodes.get( j );
      dmax = Math.max( dmax, Math.hypot( a.x - b.x, a.y - b.y ) );
    }
    double maxLag = ( p.maxLag > 0 ) ? p.maxLag : Math.ceil( dmax / 200.0 + 10.0 );

    //--- windows
    int nw = Math.min( ns, Math.max( 4, (int)Math.round( p.winLen / dt ) ) );
    int nl = Math.min( (int)Math.round( maxLag / dt ), nw - 1 );
    int hop = Math.max( 1, (int)Math.round( nw * ( 1.0 - Math.max( 0.0, Math.min( 90.0, p.overlap ) ) / 100.0 ) ) );
    if( nw >= ns ) hop = nw;
    int nwin = Math.max( 1, 1 + ( ns - nw ) / hop );
    int nfft = 1;
    while( nfft < nw + nl ) nfft *= 2;
    r.nl = nl; r.nWindows = nwin; r.winSamples = nw; r.hopSamples = hop;
    double df = 1.0 / ( nfft * dt );
    double fnyq = 0.5 / dt;
    double fmax = ( p.fmax > 0 ) ? Math.min( p.fmax, fnyq ) : fnyq;
    double fmin = Math.max( 0.0, p.fmin );
    double[] mask = csPluginInterferometria.bandMask( nfft, df, fmin, fmax );
    int kLo = nfft / 2, kHi = 0;                 // bins with mask > 0
    for( int k = 0; k <= nfft / 2; k++ ) if( mask[k] > 0 ) { kLo = Math.min( kLo, k ); kHi = Math.max( kHi, k ); }
    if( kHi < kLo ) throw new Exception( "Faixa de frequência vazia" );
    int nb = kHi - kLo + 1;
    double[] taper = csPluginInterferometria.tukey( nw, 0.05 );
    csPluginInterferometria.Params ip = new csPluginInterferometria.Params();
    ip.tempNorm = p.tempNorm; ip.ramWin = p.ramWin; ip.whiten = p.whiten;
    int nram = Math.max( 1, (int)Math.round( p.ramWin / dt ) );

    long bytes = (long)n * nwin * nb * 2 * 4;
    long free = Runtime.getRuntime().maxMemory() - ( Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory() );
    if( bytes > 0.6 * free ) throw new Exception( String.format( Locale.US,
        "Memória insuficiente: os espectros precisam de %.0f MB (livre %.0f MB). Reduza a faixa de frequência, o trecho ou o número de nodes.", bytes / 1e6, free / 1e6 ) );

    //--- spectra of every node and window (only bins kLo..kHi), read one node at a time
    float[][][] spec = new float[n][][];          // [node][window][2*nb] (re, im interleaved); null window = no data
    AtomicBoolean stop = new AtomicBoolean( false );
    for( int i = 0; i < n; i++ ) {
      csTomo.Node nd = nodes.get( i );
      if( prog != null && !prog.step( "Lendo e preparando " + nd.label(), i, n ) ) throw new InterruptedException();
      float[] s = readTrace( nd, i0, ns );
      spec[i] = new float[nwin][];
      double[] re = new double[nfft], im = new double[nfft];
      for( int w = 0; w < nwin; w++ ) {
        boolean dead = true;
        for( int k = w * hop; k < w * hop + nw; k++ ) if( s[k] != 0f ) { dead = false; break; }
        if( dead ) continue;
        csPluginInterferometria.preprocess( s, w * hop, nw, taper, mask, nram, ip, re, im );
        float[] o = new float[2 * nb];
        for( int k = 0; k < nb; k++ ) { o[2*k] = (float)re[kLo + k]; o[2*k+1] = (float)im[kLo + k]; }
        spec[i][w] = o;
      }
    }

    //--- all pairs, in parallel
    final int fn = n, fnb = nb, fkLo = kLo, fnfft = nfft, fnl = nl, fnwin = nwin;
    List<Pair> pairs = new ArrayList<Pair>();
    for( int i = 0; i < n; i++ ) for( int j = i + 1; j < n; j++ ) {
      Pair pr = new Pair();
      pr.a = i; pr.b = j;
      csTomo.Node a = nodes.get( i ), b = nodes.get( j );
      pr.dist = Math.hypot( b.x - a.x, b.y - a.y );
      double az = Math.toDegrees( Math.atan2( b.x - a.x, b.y - a.y ) );
      pr.azim = ( az < 0 ) ? az + 360.0 : az;
      pairs.add( pr );
    }
    int npair = pairs.size();
    AtomicInteger done = new AtomicInteger();
    final double fdt = dt;
    IntStream.range( 0, npair ).parallel().forEach( ip2 -> {
      if( stop.get() ) return;
      Pair pr = pairs.get( ip2 );
      double[] re = new double[fnfft], im = new double[fnfft];
      int cnt = 0;
      for( int w = 0; w < fnwin; w++ ) {
        float[] A = spec[pr.a][w], B = spec[pr.b][w];
        if( A == null || B == null ) continue;
        cnt++;
        for( int k = 0; k < fnb; k++ ) {
          double ar = A[2*k], ai = A[2*k+1], br = B[2*k], bi = B[2*k+1];
          re[fkLo + k] += ar * br + ai * bi;           // conj(A) * B
          im[fkLo + k] += ar * bi - ai * br;
        }
      }
      pr.nwin = cnt;
      for( int k = 1; k < fnfft / 2; k++ ) { re[fnfft - k] = re[k]; im[fnfft - k] = -im[k]; }   // Hermitian
      im[0] = 0; im[fnfft / 2] = 0;
      csClockXcorr.ifft( re, im );
      float[] two = new float[2 * fnl + 1];
      for( int l = -fnl; l <= fnl; l++ ) two[l + fnl] = (float)re[( l + fnfft ) % fnfft];
      float[] sym = new float[fnl + 1];
      for( int l = 0; l <= fnl; l++ ) sym[l] = two[fnl + l] + two[fnl - l];
      if( fnl >= 0 ) sym[0] = two[fnl];
      qc( pr, two, sym, fnl, fdt, p );
      normalize( two );
      normalize( sym );
      pr.two = two; pr.sym = sym;
      int d = done.incrementAndGet();
      if( prog != null && ( d % 50 == 0 || d == npair ) && !prog.step( "Correlação dos pares", d, npair ) ) stop.set( true );
    } );
    if( stop.get() ) throw new InterruptedException();
    pairs.sort( ( x, y ) -> Double.compare( x.dist, y.dist ) );
    r.pairs = pairs;
    int nNoData = 0;
    for( Pair pr : pairs ) if( pr.nwin == 0 ) nNoData++;
    if( nNoData > 0 ) r.warnings.add( nNoData + " par(es) sem nenhuma janela com dado nos dois nodes (traço zerado)" );

    //--- supergather
    int nbin = Math.max( 1, (int)Math.floor( dmax / p.dx ) + 1 );
    r.superTraces = new float[nbin][nl + 1];
    r.fold = new int[nbin];
    for( Pair pr : pairs ) {
      if( pr.nwin == 0 || pr.dist < p.dmin ) continue;
      int k = (int)Math.floor( pr.dist / p.dx );
      if( k >= nbin ) continue;
      float[] o = r.superTraces[k];
      for( int l = 0; l <= nl; l++ ) o[l] += pr.sym[l];
      r.fold[k]++;
    }
    for( int k = 0; k < nbin; k++ ) if( r.fold[k] > 0 ) for( int l = 0; l <= nl; l++ ) r.superTraces[k][l] /= r.fold[k];
    boolean[] use = new boolean[nbin];
    int nLow = 0;
    for( int k = 0; k < nbin; k++ ) {
      use[k] = r.fold[k] >= Math.max( 1, p.minFold );
      if( r.fold[k] > 0 && !use[k] ) { java.util.Arrays.fill( r.superTraces[k], 0f ); nLow++; }
    }
    if( nLow > 0 ) r.warnings.add( nLow + " classe(s) de offset com menos de " + p.minFold + " pares tratadas como vazias" );
    r.interp = new boolean[nbin];
    if( p.fillGaps ) {
      int prev = -1;
      for( int k = 0; k < nbin; k++ ) {
        if( !use[k] ) continue;
        if( prev >= 0 && k - prev > 1 && ( k - prev ) * p.dx <= p.maxGap + 1e-6 ) {
          for( int m = prev + 1; m < k; m++ ) {
            float w = (float)( m - prev ) / ( k - prev );
            for( int l = 0; l <= nl; l++ ) r.superTraces[m][l] = ( 1f - w ) * r.superTraces[prev][l] + w * r.superTraces[k][l];
            r.interp[m] = true;
          }
        }
        prev = k;
      }
    }
    return r;
  }

  private static void normalize( float[] o ) {
    float m = 0f;
    for( float v : o ) m = Math.max( m, Math.abs( v ) );
    if( m > 0f ) for( int j = 0; j < o.length; j++ ) o[j] /= m;
  }

  /** SNR and asymmetry in the signal window of the pair */
  private static void qc( Pair pr, float[] two, float[] sym, int nl, double dt, Params p ) {
    int l0 = (int)Math.max( 0, Math.floor( ( pr.dist / p.qcCmax - p.qcPad ) / dt ) );
    int l1 = (int)Math.min( nl, Math.ceil( ( pr.dist / p.qcCmin + p.qcPad ) / dt ) );
    double mx = 0, ep = 0, em = 0;
    for( int l = l0; l <= l1; l++ ) {
      mx = Math.max( mx, Math.abs( sym[l] ) );
      ep += (double)two[nl + l] * two[nl + l];
      em += (double)two[nl - l] * two[nl - l];
    }
    double ss = 0;
    int cnt = 0;
    for( int l = l1 + 1; l <= nl; l++ ) { ss += (double)sym[l] * sym[l]; cnt++; }
    if( cnt < 10 ) {          // window reaches the max lag: use the first quarter after lag 0 outside the window? use the whole trace
      ss = 0; cnt = 0;
      for( int l = 0; l <= nl; l++ ) { ss += (double)sym[l] * sym[l]; cnt++; }
    }
    double rms = Math.sqrt( ss / Math.max( 1, cnt ) );
    pr.snr = ( rms > 0 ) ? mx / rms : 0.0;
    pr.asym = ( ep + em > 0 ) ? ( ep - em ) / ( ep + em ) : 0.0;
  }

  private static float[] readTrace( csTomo.Node nd, int i0, int ns ) throws Exception {
    csNativeSeismicReader rd = new csNativeSeismicReader( nd.file.getPath(), 1 );
    try {
      if( !rd.moveToTrace( nd.trace, 1 ) ) throw new Exception( "Traço " + ( nd.trace + 1 ) + " não encontrado em " + nd.file.getName() );
      csSeismicTrace t = new csSeismicTrace( rd.numSamples(), rd.numHeaders() );
      if( !rd.getNextTrace( t ) ) throw new Exception( "Erro lendo o traço " + ( nd.trace + 1 ) + " de " + nd.file.getName() );
      float[] s = t.samples();
      return Arrays.copyOfRange( s, i0, i0 + ns );
    }
    finally { rd.closeFile(); }
  }

  //------------------------------------------------------------------
  // output

  /** Writes pares.cseis (two sides), pares_soma.cseis (sum of sides), supergather.cseis, pares.txt and parametros.txt */
  public static void write( File dir, Result r, Params p, String subName, File subFile ) throws IOException {
    if( !dir.isDirectory() && !dir.mkdirs() ) throw new IOException( "Não foi possível criar a pasta " + dir );
    float dtMs = (float)( r.dt * 1000.0 );
    String[][] ph = {
      { "1", "trcno", "Número do traço (par, ordem de distância)" },
      { "1", "line_a", "Linha do node A" }, { "1", "rcv_a", "Receptor do node A" },
      { "1", "line_b", "Linha do node B" }, { "1", "rcv_b", "Receptor do node B" },
      { "3", "sou_x", "X do node A" }, { "3", "sou_y", "Y do node A" },
      { "3", "rec_x", "X do node B" }, { "3", "rec_y", "Y do node B" },
      { "3", "cmp_x", "X do ponto médio" }, { "3", "cmp_y", "Y do ponto médio" },
      { "3", "offset", "Distância A-B [m]" }, { "2", "azim", "Azimute A->B [graus, horário a partir do norte]" },
      { "2", "snr", "Razão sinal/ruído (QC)" }, { "2", "asym", "Assimetria causal x acausal (E+ - E-)/(E+ + E-)" },
      { "1", "nwin", "Janelas empilhadas" },
      { "2", "delay_time", "Tempo da primeira amostra [ms] (lag)" } };
    for( int side = 0; side < 2; side++ ) {
      boolean two = side == 0;
      int nsOut = two ? 2 * r.nl + 1 : r.nl + 1;
      try( CSeisWriter w = new CSeisWriter( new File( dir, two ? "pares.cseis" : "pares_soma.cseis" ), nsOut, dtMs, ph ) ) {
        int t = 0;
        for( Pair pr : r.pairs ) {
          csTomo.Node a = r.nodes.get( pr.a ), b = r.nodes.get( pr.b );
          w.trace( two ? pr.two : pr.sym, ++t, a.line, a.rcv, b.line, b.rcv, a.x, a.y, b.x, b.y, 0.5 * ( a.x + b.x ), 0.5 * ( a.y + b.y ),
                   pr.dist, pr.azim, pr.snr, pr.asym, pr.nwin, two ? -r.nl * r.dt * 1000.0 : 0.0 );
        }
      }
    }
    String[][] sh = {
      { "1", "trcno", "Número do traço (classe de offset)" },
      { "3", "offset", "Centro da classe de offset [m]" },
      { "1", "fold", "Número de pares empilhados" },
      { "3", "off_min", "Início da classe [m]" },
      { "1", "interp", "1 = classe vazia preenchida por interpolação" } };
    try( CSeisWriter w = new CSeisWriter( new File( dir, "supergather.cseis" ), r.nl + 1, dtMs, sh ) ) {
      for( int k = 0; k < r.superTraces.length; k++ ) w.trace( r.superTraces[k], k + 1, ( k + 0.5 ) * r.dx, r.fold[k], k * r.dx, r.interp[k] ? 1 : 0 );
    }
    try( PrintWriter w = new PrintWriter( new File( dir, "pares.txt" ), "UTF-8" ) ) {
      w.println( "# par\tlinha_a\trcv_a\tlinha_b\trcv_b\tdist_m\tazim_graus\tsnr\tasym\tjanelas" );
      int t = 0;
      for( Pair pr : r.pairs ) {
        csTomo.Node a = r.nodes.get( pr.a ), b = r.nodes.get( pr.b );
        w.println( String.format( Locale.US, "%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.2f\t%.3f\t%d", ++t, a.line, a.rcv, b.line, b.rcv, pr.dist, pr.azim, pr.snr, pr.asym, pr.nwin ) );
      }
    }
    try( PrintWriter w = new PrintWriter( new File( dir, "parametros.txt" ), "UTF-8" ) ) {
      w.println( "subarranjo\t" + subName );
      w.println( "arquivo_subarranjos\t" + ( subFile != null ? subFile.getAbsolutePath() : "" ) );
      w.println( "nodes\t" + r.nodes.size() );
      w.println( "pares\t" + r.pairs.size() );
      w.println( String.format( Locale.US, "dt_s\t%g%ntrecho_s\t%g\t%g%njanela_s\t%g%nsobreposicao_pct\t%g%njanelas\t%d%nfmin_hz\t%g%nfmax_hz\t%g",
          r.dt, p.t0, p.t0 + r.nsUsed * r.dt, r.winSamples * r.dt, p.overlap, r.nWindows, p.fmin, p.fmax ) );
      w.println( "normalizacao\t" + csPluginInterferometria.NORMS[p.tempNorm] + ( p.tempNorm == 2 ? " " + p.ramWin + " s" : "" ) );
      w.println( "branqueamento\t" + ( p.whiten ? "sim" : "nao" ) );
      w.println( String.format( Locale.US, "lag_max_s\t%g%nclasse_offset_m\t%g%ndist_min_m\t%g%npreencher_vazias\t" + ( p.fillGaps ? "sim, buracos ate " + p.maxGap + " m, fold minimo " + p.minFold : "nao" ) + "%nqc_cmin\t%g%nqc_cmax\t%g%nqc_folga_s\t%g",
          r.nl * r.dt, p.dx, p.dmin, p.qcCmin, p.qcCmax, p.qcPad ) );
      for( String s : r.warnings ) w.println( "aviso\t" + s );
    }
  }

  /** Minimal writer of the SeaSeis native format (CSEIS0.4), 32-bit float samples, int/float/double headers */
  static final class CSeisWriter implements AutoCloseable {
    private final OutputStream out;
    private final int[] types;
    private final ByteBuffer buf;
    private final int ns;
    CSeisWriter( File f, int ns, float dtMs, String[][] hdrs ) throws IOException {
      this.ns = ns;
      types = new int[hdrs.length];
      int hb = 0;
      ByteBuffer h = ByteBuffer.allocate( 100000 ).order( ByteOrder.LITTLE_ENDIAN );
      h.putInt( ns ).putFloat( dtMs ).putInt( 110 ).putInt( 500 ).putInt( 0 ).putFloat( 1.0f );
      h.putDouble( 0 ).putDouble( 0 ).putInt( 0 ).putInt( 0 ).putDouble( 0 ).putDouble( 0 ).putDouble( 0 ).putDouble( 0 );
      h.putInt( 0 );                                  // ensemble keys
      h.putInt( 4 );                                  // bytes per sample
      for( int i = 0; i < hdrs.length; i++ ) { types[i] = Integer.parseInt( hdrs[i][0] ); hb += ( types[i] == 3 ) ? 8 : 4; }
      h.putInt( hb ).putInt( hdrs.length );
      for( int i = 0; i < hdrs.length; i++ ) {
        byte[] nm = hdrs[i][1].getBytes( StandardCharsets.US_ASCII ), ds = hdrs[i][2].getBytes( StandardCharsets.ISO_8859_1 );
        h.put( (byte)types[i] ).putInt( 1 ).putInt( nm.length ).put( nm ).putInt( ds.length ).put( ds );
      }
      out = new BufferedOutputStream( new FileOutputStream( f ), 1 << 20 );
      out.write( "CSEIS0.4".getBytes( StandardCharsets.US_ASCII ) );
      ByteBuffer len = ByteBuffer.allocate( 4 ).order( ByteOrder.LITTLE_ENDIAN ).putInt( h.position() );
      out.write( len.array() );
      out.write( h.array(), 0, h.position() );
      buf = ByteBuffer.allocate( hb + 4 * ns ).order( ByteOrder.LITTLE_ENDIAN );
    }
    void trace( float[] s, double... hv ) throws IOException {
      buf.clear();
      for( int i = 0; i < types.length; i++ ) {
        double v = i < hv.length ? hv[i] : 0.0;
        if( types[i] == 1 ) buf.putInt( (int)Math.round( v ) );
        else if( types[i] == 2 ) buf.putFloat( (float)v );
        else buf.putDouble( v );
      }
      for( int k = 0; k < ns; k++ ) buf.putFloat( k < s.length ? s[k] : 0f );
      out.write( buf.array(), 0, buf.position() );
    }
    @Override
    public void close() throws IOException { out.close(); }
  }
}
