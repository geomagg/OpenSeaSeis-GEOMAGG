/* f-k spectrum and phase velocity vs period images of a gather of correlations (VSG)
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BasicStroke;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.FontMetrics;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import javax.imageio.ImageIO;
import javax.swing.BorderFactory;
import javax.swing.BoxLayout;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JTabbedPane;
import javax.swing.JTextField;
import javax.swing.JToggleButton;
import javax.swing.SwingUtilities;

/**
 * f-k spectrum of a VSG whose traces are at distances x (any spacing) from the virtual source:
 * <pre>
 *   P(k,f) = | sum_x O(f,x) exp( i 2 pi k x ) | / N,    time origin of O at lag 0
 * </pre>
 * A wave leaving the virtual source (lag +x/c) is at k = +f/c; the negative lags (-x/c) are at k = -f/c, so
 * both sides of the correlation are seen separately. The sum over x is explicit: no regular spacing is needed.
 * The phase velocity vs period image is csDispersionFC (phase-shift) drawn with T = 1/f.
 */
public final class csFKPeriodo {
  /** f-k spectrum */
  public static final class FK {
    public double[] freqs;   // [nf] Hz
    public double[] ks;      // [nk] 1/m, regular
    public double[][] P;     // [nf][nk]
    public boolean oneSided; // ks >= 0 only
  }

  /**
   * @param p       uses lag0, oneSided, tmax, fmin, fmax, dmin, dmax and zeroPad
   * @param balance divide each trace by its RMS (a linear operation: the two sides of the correlation keep their ratio)
   */
  public static FK fk( float[][] traces, double[] offs, double dt, csDispersionFC.Params p, double kmax, boolean balance ) {
    int ns = traces[0].length;
    int np = ns - p.lag0, nm = p.oneSided ? 1 : p.lag0 + 1;       // samples at lags >= 0 and <= 0
    if( p.tmax > 0 ) {
      int n = (int)Math.round( p.tmax / dt ) + 1;
      np = Math.min( np, n );
      nm = Math.min( nm, n );
    }
    int nfft = 1;
    while( nfft < ( np + nm ) * Math.max( 1, p.zeroPad ) ) nfft *= 2;
    double df = 1.0 / ( nfft * dt );
    int k0 = Math.max( 1, (int)Math.ceil( p.fmin / df ) ), k1 = Math.min( nfft / 2, (int)Math.floor( p.fmax / df ) );
    if( k1 <= k0 ) throw new IllegalArgumentException( "Banda de períodos muito estreita para o lag usado" );
    int nf = k1 - k0 + 1, nk = p.oneSided ? 301 : 601;
    FK r = new FK();
    r.oneSided = p.oneSided;
    r.freqs = new double[nf];
    for( int j = 0; j < nf; j++ ) r.freqs[j] = ( k0 + j ) * df;
    r.ks = new double[nk];
    double ka = p.oneSided ? 0.0 : -kmax, dk = ( kmax - ka ) / ( nk - 1 );
    for( int i = 0; i < nk; i++ ) r.ks[i] = ka + i * dk;
    double[][] ar = new double[nf][nk], ai = new double[nf][nk];
    double[] re = new double[nfft], im = new double[nfft];
    int used = 0;
    for( int it = 0; it < traces.length; it++ ) {
      double x = Math.abs( offs[it] );
      if( Double.isNaN( x ) || x < p.dmin || x > p.dmax ) continue;
      float[] s = traces[it];
      Arrays.fill( re, 0.0 );
      Arrays.fill( im, 0.0 );
      double sum = 0.0;
      for( int j = 1 - nm; j < np; j++ ) {
        double v = s[p.lag0 + j] * taper( j, j >= 0 ? np : nm );
        re[j >= 0 ? j : nfft + j] = v;
        sum += v * v;
      }
      if( sum == 0.0 ) continue;                                // dead trace
      double g = balance ? 1.0 / Math.sqrt( sum / ( np + nm - 1 ) ) : 1.0;
      csClockXcorr.fft( re, im );
      // exp( i 2 pi k x ) for the regular ks, by recurrence
      double cr = Math.cos( 2 * Math.PI * dk * x ), ci = Math.sin( 2 * Math.PI * dk * x );
      double sr = g * Math.cos( 2 * Math.PI * ka * x ), si = g * Math.sin( 2 * Math.PI * ka * x );
      for( int i = 0; i < nk; i++ ) {
        for( int j = 0; j < nf; j++ ) {
          double a = re[k0 + j], b = im[k0 + j];
          ar[j][i] += a * sr - b * si;
          ai[j][i] += a * si + b * sr;
        }
        double t = sr * cr - si * ci;
        si = sr * ci + si * cr;
        sr = t;
      }
      used++;
    }
    if( used < 2 ) throw new IllegalArgumentException( "Só " + used + " traço(s) com offset na faixa pedida" );
    r.P = new double[nf][nk];
    for( int j = 0; j < nf; j++ ) for( int i = 0; i < nk; i++ ) r.P[j][i] = Math.hypot( ar[j][i], ai[j][i] ) / used;
    return r;
  }
  /** Cosine taper over the last 10% of the n lags of one side */
  private static double taper( int j, int n ) {
    int a = Math.abs( j ), ne = Math.max( 1, n / 10 );
    return a < n - ne ? 1.0 : 0.5 + 0.5 * Math.cos( Math.PI * ( a - ( n - ne ) ) / ne );
  }

  //====================================================================
  // Separation along a line of the f-k plane (Scholte / guided modes)
  //====================================================================
  /**
   * Filter line |k| = kb(f), the same for k > 0 and k < 0. With fewer than 2 drawn points it is the velocity line
   * kb = f / c (one drawn point: the line through it). Drawn points (|k| [1/m], f) are joined by straight segments;
   * beyond the first/last point the line keeps the velocity of that point.
   */
  public static final class Line {
    public double c = 1500.0;
    public final List<double[]> pts = new ArrayList<double[]>();   // {|k| [1/m], f [Hz]}

    public double kAt( double f ) {
      if( pts.isEmpty() ) return f / c;
      if( pts.size() == 1 ) return f * pts.get( 0 )[0] / pts.get( 0 )[1];
      List<double[]> s = sorted();
      double[] a = s.get( 0 ), b = s.get( s.size() - 1 );
      if( f <= a[1] ) return f * a[0] / a[1];
      if( f >= b[1] ) return f * b[0] / b[1];
      for( int i = 1; i < s.size(); i++ ) {
        double[] p = s.get( i - 1 ), q = s.get( i );
        if( f <= q[1] ) return q[1] == p[1] ? q[0] : p[0] + ( q[0] - p[0] ) * ( f - p[1] ) / ( q[1] - p[1] );
      }
      return f * b[0] / b[1];
    }
    public List<double[]> sorted() {
      List<double[]> s = new ArrayList<double[]>( pts );
      s.sort( ( p, q ) -> Double.compare( p[1], q[1] ) );
      return s;
    }
    public String describe() {
      return pts.size() < 2 ? String.format( Locale.US, "c = %.0f m/s", pts.isEmpty() ? c : pts.get( 0 )[1] / pts.get( 0 )[0] )
          : "linha desenhada (" + pts.size() + " pontos)";
    }
  }

  /** Result of separate(): out[0] = beyond the line (|k| > kb: slow, Scholte), out[1] = the rest (guided modes) */
  public static final class Split {
    public float[][] slow, fast;
    public int nUsed, nk;
    public double dk, kmax, fmin, fmax;
  }

  /**
   * Splits the traces in the f-k plane along the line: for each frequency the traces at offsets x_j (any spacing)
   * are written as plane waves, d(x_j) = sum_k m(k) exp( -i 2 pi k x_j ), with the minimum-norm damped least squares
   * m = G^H (G G^H + eps I)^-1 d on a regular k grid (|k| <= kmax). The slow part keeps the m(k) with |k| beyond the
   * line (cosine edge of +/- taper/2 of kb); the fast part is the band-limited input minus the slow part, so
   * slow + fast = input inside the band. Both are band-limited to fmin..fmax (cosine edges of 20%).
   * The time origin does not matter: it multiplies every trace by the same phase.
   */
  public static Split separate( float[][] traces, double[] offs, double dt, double fmin, double fmax, double kmax, Line line, double taper, int iters ) {
    int ntr = traces.length, ns = traces[0].length;
    int[] use = new int[ntr];
    int nx = 0;
    double xa = Double.MAX_VALUE, xb = -Double.MAX_VALUE;
    for( int i = 0; i < ntr; i++ ) {
      double x = Math.abs( offs[i] );
      if( Double.isNaN( x ) || Double.isInfinite( x ) ) continue;
      use[nx++] = i;
      xa = Math.min( xa, x ); xb = Math.max( xb, x );
    }
    if( nx < 3 ) throw new IllegalArgumentException( "São necessários pelo menos 3 traços com offset" );
    double aper = xb - xa;
    if( aper <= 0 ) throw new IllegalArgumentException( "Todos os traços têm o mesmo offset: não há número de onda" );
    final int nX = nx;
    final double[] x = new double[nx];
    for( int j = 0; j < nx; j++ ) x[j] = Math.abs( offs[use[j]] );
    double dk0 = 0.5 / aper;
    int nh0 = (int)Math.ceil( kmax / dk0 );
    if( nh0 > 1000 ) { nh0 = 1000; dk0 = kmax / nh0; }
    final int nh = nh0, nk = 2 * nh + 1;
    final double dk = dk0;
    final double[] ks = new double[nk];
    for( int i = 0; i < nk; i++ ) ks[i] = ( i - nh ) * dk;
    // G[j][i] = exp( -i 2 pi k_i x_j )
    final double[][] gr = new double[nx][nk], gi = new double[nx][nk];
    for( int j = 0; j < nx; j++ ) for( int i = 0; i < nk; i++ ) {
      double ang = -2 * Math.PI * ks[i] * x[j];
      gr[j][i] = Math.cos( ang ); gi[j][i] = Math.sin( ang );
    }
    int n2 = 1;
    while( n2 < 2 * ns ) n2 *= 2;
    final int nfft = n2;
    final double df = 1.0 / ( nfft * dt ), nyq = 0.5 / dt;
    final double fa = 0.8 * fmin, fb = Math.min( nyq, 1.2 * fmax );
    final double[][] re = new double[nx][nfft], im = new double[nx][nfft];
    for( int j = 0; j < nx; j++ ) {
      float[] s = traces[use[j]];
      for( int t = 0; t < ns; t++ ) re[j][t] = s[t];
      csClockXcorr.fft( re[j], im[j] );
    }
    final double[][] sre = new double[nx][nfft], sim = new double[nx][nfft], fre = new double[nx][nfft], fim = new double[nx][nfft];
    java.util.stream.IntStream.range( 1, nfft / 2 ).parallel().forEach( b -> {
      double f = b * df, w;
      if( f <= fa || f >= fb ) return;
      if( f < fmin ) w = 0.5 - 0.5 * Math.cos( Math.PI * ( f - fa ) / ( fmin - fa ) );
      else if( f > fmax ) w = 0.5 + 0.5 * Math.cos( Math.PI * ( f - fmax ) / ( fb - fmax ) );
      else w = 1.0;
      double[] dr = new double[nX], di = new double[nX];
      for( int j = 0; j < nX; j++ ) { dr[j] = re[j][b]; di[j] = im[j][b]; }
      double[] mr = new double[nk], mi = new double[nk];
      planeWaves( gr, gi, dr, di, iters, mr, mi );
      double kb = line.kAt( f ), half = 0.5 * taper * kb;
      for( int i = 0; i < nk; i++ ) {
        double ak = Math.abs( ks[i] ), msk;
        if( ak <= kb - half ) msk = 0;
        else if( ak >= kb + half || half <= 0 ) msk = 1;
        else msk = 0.5 - 0.5 * Math.cos( Math.PI * ( ak - ( kb - half ) ) / ( 2 * half ) );
        mr[i] *= msk; mi[i] *= msk;
      }
      for( int j = 0; j < nX; j++ ) {
        double sr = 0, si = 0;
        for( int i = 0; i < nk; i++ ) { sr += gr[j][i] * mr[i] - gi[j][i] * mi[i]; si += gr[j][i] * mi[i] + gi[j][i] * mr[i]; }
        sre[j][b] = w * sr; sim[j][b] = w * si;
        fre[j][b] = w * dr[j] - sre[j][b]; fim[j][b] = w * di[j] - sim[j][b];
        sre[j][nfft - b] = sre[j][b]; sim[j][nfft - b] = -sim[j][b];
        fre[j][nfft - b] = fre[j][b]; fim[j][nfft - b] = -fim[j][b];
      }
    } );
    Split r = new Split();
    r.slow = new float[ntr][ns];
    r.fast = new float[ntr][ns];
    for( int j = 0; j < nx; j++ ) {
      csClockXcorr.ifft( sre[j], sim[j] );
      csClockXcorr.ifft( fre[j], fim[j] );
      for( int t = 0; t < ns; t++ ) { r.slow[use[j]][t] = (float)sre[j][t]; r.fast[use[j]][t] = (float)fre[j][t]; }
    }
    r.nUsed = nx; r.nk = nk; r.dk = dk; r.kmax = nh * dk; r.fmin = fmin; r.fmax = fmax;
    return r;
  }

  /**
   * Plane-wave amplitudes m (nk) of the data d (nx) at one frequency: m = W G^H (G W G^H + eps I)^-1 d, W = diag(w).
   * First w = 1 (minimum norm); then `iters` re-weightings w = |m| / max|m| (+1e-4), which concentrate the energy
   * on the few wavenumbers that explain the data (less leakage across the line). eps = 1% of the mean diagonal.
   */
  static void planeWaves( double[][] gr, double[][] gi, double[] dr, double[] di, int iters, double[] mr, double[] mi ) {
    int nx = dr.length, nk = gr[0].length;
    double[] w = new double[nk];
    java.util.Arrays.fill( w, 1.0 );
    double[][] cr = new double[nx][nx], ci = new double[nx][nx];
    double[] yr = new double[nx], yi = new double[nx];
    for( int it = 0; it <= iters; it++ ) {
      double tr = 0;
      for( int j = 0; j < nx; j++ ) for( int l = 0; l <= j; l++ ) {
        double sr = 0, si = 0;
        double[] gjr = gr[j], gji = gi[j], glr = gr[l], gli = gi[l];
        for( int i = 0; i < nk; i++ ) {
          double wi = w[i];
          sr += wi * ( gjr[i] * glr[i] + gji[i] * gli[i] );
          si += wi * ( gji[i] * glr[i] - gjr[i] * gli[i] );
        }
        cr[j][l] = sr; ci[j][l] = si;
        if( l == j ) tr += sr;
      }
      double eps = 0.01 * tr / nx;
      for( int j = 0; j < nx; j++ ) cr[j][j] += eps;
      // Cholesky in place (lower triangle): C = L L^H
      for( int j = 0; j < nx; j++ ) {
        for( int l = 0; l <= j; l++ ) {
          double sr = cr[j][l], si = ci[j][l];
          for( int m = 0; m < l; m++ ) {
            sr -= cr[j][m] * cr[l][m] + ci[j][m] * ci[l][m];
            si -= ci[j][m] * cr[l][m] - cr[j][m] * ci[l][m];
          }
          if( l == j ) { cr[j][j] = Math.sqrt( Math.max( sr, 1e-300 ) ); ci[j][j] = 0; }
          else { cr[j][l] = sr / cr[l][l]; ci[j][l] = si / cr[l][l]; }
        }
      }
      // L z = d, L^H y = z
      for( int j = 0; j < nx; j++ ) {
        double sr = dr[j], si = di[j];
        for( int m = 0; m < j; m++ ) { sr -= cr[j][m] * yr[m] - ci[j][m] * yi[m]; si -= cr[j][m] * yi[m] + ci[j][m] * yr[m]; }
        yr[j] = sr / cr[j][j]; yi[j] = si / cr[j][j];
      }
      for( int j = nx - 1; j >= 0; j-- ) {
        double sr = yr[j], si = yi[j];
        for( int m = j + 1; m < nx; m++ ) { sr -= cr[m][j] * yr[m] + ci[m][j] * yi[m]; si -= cr[m][j] * yi[m] - ci[m][j] * yr[m]; }
        yr[j] = sr / cr[j][j]; yi[j] = si / cr[j][j];
      }
      double mx = 0;
      for( int i = 0; i < nk; i++ ) {
        double sr = 0, si = 0;
        for( int j = 0; j < nx; j++ ) { sr += gr[j][i] * yr[j] + gi[j][i] * yi[j]; si += gr[j][i] * yi[j] - gi[j][i] * yr[j]; }
        mr[i] = w[i] * sr; mi[i] = w[i] * si;
        mx = Math.max( mx, Math.hypot( mr[i], mi[i] ) );
      }
      if( it == iters || mx == 0 ) break;
      for( int i = 0; i < nk; i++ ) w[i] = Math.hypot( mr[i], mi[i] ) / mx + 1e-4;
    }
  }

  //====================================================================
  // Display
  //====================================================================
  /** What the Filtrar button keeps */
  public static final int KEEP_SCHOLTE = 0, KEEP_GUIDED = 1, KEEP_BOTH = 2;
  public static final String[] KEEP = { "Scholte (muta acima da linha)", "Onda guiada na água (muta abaixo da linha)", "As duas (dois painéis)" };

  /** Called by the window's Filtrar button: filters the VSG along the line; returns a message for the window */
  public interface Splitter {
    String split( Line line, double taper, int keep ) throws Exception;
  }

  /** Window with two tabs: f-k and phase velocity vs period. Picks {f, c} are shared by both. */
  public static final class Frame extends JFrame {
    private final Line myLine = new Line();
    private final Splitter mySplitter;
    private final JTextField myCut = new JTextField( "1500", 5 );
    private final JTextField myTaper = new JTextField( "20", 3 );
    private final JToggleButton myDraw = new JToggleButton( "Desenhar linha" );
    private final JCheckBox myShowLine = new JCheckBox( "Linha do filtro", false );
    private final JComboBox<String> myKeep = new JComboBox<String>( KEEP );
    private final JTextField myFa = new JTextField( 5 ), myFb = new JTextField( 5 );
    private double myFlo, myFhi;                 // frequency range computed [Hz]
    private final FK myFK;
    private final csDispersionFC.Image myImg;
    private final int[] myMaxC;                 // [nf of myImg] velocity index of the maximum
    private final double[] myMaxK;              // [nf of myFK] maximum over k
    private final double myMaxAll;
    private final String myTitle;
    private final List<double[]> myPicks = new ArrayList<double[]>();
    private final JCheckBox myNormF = new JCheckBox( "Normalizar por frequência", true );
    private final JCheckBox myDb = new JCheckBox( "dB (30 dB)", false );
    private final JCheckBox myShowMax = new JCheckBox( "Máximos", true );
    private final JCheckBox myLimits = new JCheckBox( "Limites", true );
    private final JComboBox<String> myCmap = new JComboBox<String>( csDispersionFC.COLORMAPS );
    private final JLabel myCursor = new JLabel( " " );
    private final JTabbedPane myTabs = new JTabbedPane();
    private int[] myLut = csDispersionFC.colormapLut( "viridis" );
    final Plot myPlotFK, myPlotT;

    public Frame( FK fk, csDispersionFC.Image img, double tmin, double tmax, String title, String info ) {
      this( fk, img, tmin, tmax, title, info, null );
    }
    public Frame( FK fk, csDispersionFC.Image img, double tmin, double tmax, String title, String info, Splitter splitter ) {
      super( "FK e velocidade x período — " + title );
      mySplitter = splitter;
      myFK = fk;
      myImg = img;
      myTitle = title;
      myMaxC = csDispersionFC.maxPerFrequency( img );
      myMaxK = new double[fk.freqs.length];
      double all = 0;
      for( int j = 0; j < myMaxK.length; j++ ) {
        for( double v : fk.P[j] ) myMaxK[j] = Math.max( myMaxK[j], v );
        all = Math.max( all, myMaxK[j] );
      }
      myMaxAll = all > 0 ? all : 1;
      setDefaultCloseOperation( DISPOSE_ON_CLOSE );
      double[] f = img.freqs;
      myPlotFK = new PlotFK( fk.ks[0] * 1000, fk.ks[fk.ks.length - 1] * 1000, fk.freqs[0], fk.freqs[fk.freqs.length - 1] );
      myPlotT = new PlotT( Math.max( tmin, 1 / f[f.length - 1] ), Math.min( tmax, 1 / f[0] ), img.vels[0], img.vels[img.vels.length - 1] );
      myTabs.addTab( "FK", myPlotFK );
      myTabs.addTab( "Velocidade de fase x período", myPlotT );

      JLabel lInfo = new JLabel( "<html>" + info + "</html>" );
      lInfo.setBorder( BorderFactory.createEmptyBorder( 3, 8, 3, 8 ) );
      JPanel row1 = new JPanel( new FlowLayout( FlowLayout.LEFT, 6, 1 ) );
      row1.add( myNormF ); row1.add( myDb ); row1.add( myShowMax ); row1.add( myLimits );
      row1.add( new JLabel( "Cores:" ) ); row1.add( myCmap );
      myFlo = Math.max( fk.freqs[0], img.freqs[0] );
      myFhi = Math.min( fk.freqs[fk.freqs.length - 1], img.freqs[img.freqs.length - 1] );
      JButton bAll = new JButton( "Tudo" );
      row1.add( new JLabel( "   f [Hz] mín" ) ); row1.add( myFa ); row1.add( new JLabel( "máx" ) ); row1.add( myFb ); row1.add( bAll );
      myFa.setToolTipText( "Faixa de frequência mostrada nas duas abas (no período, T = 1/f). Enter aplica; vazio = até o fim do que foi calculado" );
      myFb.setToolTipText( myFa.getToolTipText() );
      bAll.setToolTipText( "Volta a mostrar toda a faixa calculada" );
      myFa.addActionListener( e -> applyView() );
      myFb.addActionListener( e -> applyView() );
      bAll.addActionListener( e -> { myFa.setText( "" ); myFb.setText( "" ); applyView(); } );
      JButton bHelp = new JButton( "Ajuda" ), bPng = new JButton( "Salvar PNG..." ), bCsv = new JButton( "Exportar CSV..." ), bClr = new JButton( "Limpar picks" );
      JPanel row2 = new JPanel( new FlowLayout( FlowLayout.LEFT, 6, 1 ) );
      row2.add( bHelp ); row2.add( bPng ); row2.add( bCsv ); row2.add( bClr );
      row2.add( new JLabel( "  Clique esquerdo: pick   direito: apaga pick" ) );
      JPanel rowF = new JPanel( new FlowLayout( FlowLayout.LEFT, 6, 1 ) );
      JButton bClrLine = new JButton( "Limpar linha" ), bSplit = new JButton( "Filtrar" );
      rowF.add( myShowLine );
      rowF.add( new JLabel( "c corte [m/s]" ) ); rowF.add( myCut );
      rowF.add( myDraw ); rowF.add( bClrLine );
      rowF.add( new JLabel( "borda [%]" ) ); rowF.add( myTaper );
      rowF.add( new JLabel( "Manter:" ) ); rowF.add( myKeep );
      rowF.add( bSplit );
      myShowLine.setToolTipText( "Mostra a linha do filtro no FK e na velocidade x período" );
      myCut.setToolTipText( "Linha reta de velocidade |k| = f/c (sem pontos desenhados). Mais lento que c (|k| maior) = Scholte" );
      myDraw.setToolTipText( "No FK: clique esquerdo põe um ponto da linha, direito apaga o ponto mais perto. Os pontos valem para k > 0 e k < 0" );
      myTaper.setToolTipText( "Largura da borda suave do filtro, em % do número de onda da linha" );
      bSplit.setToolTipText( "Abre o VSG filtrado num painel novo (na banda de períodos usada): Scholte = muta acima da linha (o que é mais rápido que ela); onda guiada = muta abaixo da linha" );
      myKeep.setToolTipText( "No FK, acima da linha = mais rápido (onda guiada na água), abaixo = mais lento (Scholte)" );
      bSplit.setEnabled( splitter != null );
      myCut.addActionListener( e -> { readCut(); myShowLine.setSelected( true ); repaint(); } );
      myShowLine.addActionListener( e -> repaint() );
      myDraw.addActionListener( e -> {
        if( myDraw.isSelected() ) { myShowLine.setSelected( true ); myTabs.setSelectedComponent( myPlotFK ); }
        myCursor.setText( myDraw.isSelected() ? "Desenhando a linha no FK: clique esquerdo = ponto, direito = apaga" : " " );
        repaint();
      } );
      bClrLine.addActionListener( e -> { myLine.pts.clear(); repaint(); } );
      bSplit.addActionListener( e -> split() );
      myFa.setText( csDispersionFC.fmt( myFlo ) ); myFb.setText( csDispersionFC.fmt( myFhi ) );
      applyView();
      JPanel row3 = new JPanel( new FlowLayout( FlowLayout.LEFT, 8, 1 ) );
      row3.add( myCursor );
      JPanel top = new JPanel();
      top.setLayout( new BoxLayout( top, BoxLayout.Y_AXIS ) );
      for( javax.swing.JComponent c : new javax.swing.JComponent[]{ lInfo, row1, row2, rowF, row3 } ) { c.setAlignmentX( 0f ); top.add( c ); }
      getContentPane().add( top, BorderLayout.NORTH );
      getContentPane().add( myTabs, BorderLayout.CENTER );
      myTabs.setPreferredSize( new Dimension( 900, 600 ) );
      myLimits.setToolTipText( "FK: Nyquist espacial e as velocidades mín/máx. Velocidade x período: aliasing c = 2·Δx/T e comprimento de onda = offset máximo, c = x/T" );
      for( JCheckBox b : new JCheckBox[]{ myNormF, myDb, myShowMax, myLimits } ) b.addActionListener( e -> redraw() );
      myCmap.addActionListener( e -> { myLut = csDispersionFC.colormapLut( (String)myCmap.getSelectedItem() ); redraw(); } );
      bHelp.addActionListener( e -> csClockHelp.showFK( this ) );
      bPng.addActionListener( e -> savePng() );
      bCsv.addActionListener( e -> saveCsv() );
      bClr.addActionListener( e -> { myPicks.clear(); repaint(); } );
      pack();
    }
    /** Frequency range shown: f axis of the FK, T = 1/f axis of the velocity x period */
    private void applyView() {
      double[] r = csDispersionFC.viewRange( this, myFa, myFb, myFlo, myFhi );
      if( r == null ) return;
      myPlotFK.y0 = r[0]; myPlotFK.y1 = r[1];
      myPlotT.x0 = 1 / r[1]; myPlotT.x1 = 1 / r[0];
      redraw();
    }
    private boolean readCut() {
      try {
        double c = Double.parseDouble( myCut.getText().trim().replace( ',', '.' ) );
        if( c <= 0 ) throw new NumberFormatException();
        myLine.c = c;
        return true;
      }
      catch( NumberFormatException ex ) {
        JOptionPane.showMessageDialog( this, "Velocidade de corte inválida", "Filtro", JOptionPane.ERROR_MESSAGE );
        return false;
      }
    }
    private void split() {
      if( !readCut() ) return;
      double taper;
      try { taper = Double.parseDouble( myTaper.getText().trim().replace( ',', '.' ) ) / 100.0; }
      catch( NumberFormatException ex ) { taper = -1; }
      if( taper < 0 || taper > 1 ) { JOptionPane.showMessageDialog( this, "Borda: 0 a 100 %", "Filtro", JOptionPane.ERROR_MESSAGE ); return; }
      myShowLine.setSelected( true );
      repaint();
      setCursor( java.awt.Cursor.getPredefinedCursor( java.awt.Cursor.WAIT_CURSOR ) );
      try { myCursor.setText( mySplitter.split( myLine, taper, myKeep.getSelectedIndex() ) ); }
      catch( Exception ex ) { JOptionPane.showMessageDialog( this, "Falha na separação:\n" + ex.getMessage(), "Filtro", JOptionPane.ERROR_MESSAGE ); }
      finally { setCursor( java.awt.Cursor.getDefaultCursor() ); }
    }
    /** The filter line as a path in plot coordinates: x(f) for f from y0..y1 (FK) or c(T) (velocity x period) */
    void drawLine( Plot p, Graphics2D g, boolean fk ) {
      if( !myShowLine.isSelected() ) return;
      g.setColor( Color.cyan );
      g.setStroke( new BasicStroke( 2f ) );
      int[] signs = !fk || myFK.oneSided ? new int[]{ 1 } : new int[]{ 1, -1 };
      for( int s : signs ) {
        java.awt.geom.Path2D path = new java.awt.geom.Path2D.Double();
        for( int i = 0; i <= 300; i++ ) {
          double f, xx, yy;
          if( fk ) { f = p.y0 + i / 300.0 * ( p.y1 - p.y0 ); xx = s * 1000 * myLine.kAt( f ); yy = f; }
          else { double t = p.x0 + i / 300.0 * ( p.x1 - p.x0 ); f = 1 / t; xx = t; double k = myLine.kAt( f ); yy = k > 0 ? f / k : p.y1; }
          if( i == 0 ) path.moveTo( p.px( xx ), p.py( yy ) ); else path.lineTo( p.px( xx ), p.py( yy ) );
        }
        g.draw( path );
        if( fk ) for( double[] q : myLine.pts ) {
          int x = p.px( s * 1000 * q[0] ), y = p.py( q[1] );
          g.fillRect( x - 3, y - 3, 7, 7 );
        }
      }
      g.setFont( g.getFont().deriveFont( Font.BOLD, 12f ) );
      if( fk ) {
        double f = p.y0 + 0.85 * ( p.y1 - p.y0 ), kx = 1000 * myLine.kAt( f );
        g.drawString( "Scholte", p.px( kx ) + 6, p.py( f ) );
        g.drawString( "onda guiada", p.px( myFK.oneSided ? 0.15 * kx : 0 ) - ( myFK.oneSided ? 0 : 35 ), p.py( f ) );
      }
      else {
        double t = p.x0 + 0.85 * ( p.x1 - p.x0 ), k = myLine.kAt( 1 / t ), c = k > 0 ? 1 / t / k : p.y1;
        g.drawString( "onda guiada", p.px( t ) - 40, p.py( c ) - 8 );
        g.drawString( "Scholte", p.px( t ) - 20, p.py( c ) + 18 );
      }
      g.setFont( g.getFont().deriveFont( Font.PLAIN, 11f ) );
    }

    private void redraw() {
      myPlotFK.myBuf = null;
      myPlotT.myBuf = null;
      repaint();
    }
    /** Amplitude 0..1 -> color scale 0..1 */
    private double scale( double v ) {
      if( !myDb.isSelected() ) return v;
      return v <= 0 ? 0 : Math.max( 0, 1 + 20 * Math.log10( v ) / 30.0 );
    }

    private File ask( String name, String ext ) {
      File dir = csTomo.saveDir();             // folder of the supergather
      JFileChooser fc = new JFileChooser( dir );
      fc.setSelectedFile( new File( dir, name + ext ) );
      if( fc.showSaveDialog( this ) != JFileChooser.APPROVE_OPTION ) return null;
      File f = fc.getSelectedFile();
      if( !f.getName().toLowerCase().endsWith( ext ) ) f = new File( f.getPath() + ext );
      if( f.exists() && JOptionPane.showConfirmDialog( this, f.getName() + " já existe. Substituir?", "Salvar", JOptionPane.YES_NO_OPTION ) != JOptionPane.YES_OPTION ) return null;
      return f;
    }
    private void savePng() {
      Plot p = (Plot)myTabs.getSelectedComponent();
      File f = ask( p == myPlotFK ? "fk" : "velocidade_periodo", ".png" );
      if( f == null ) return;
      BufferedImage im = new BufferedImage( p.getWidth(), p.getHeight(), BufferedImage.TYPE_INT_RGB );
      Graphics2D g = im.createGraphics();
      p.paint( g );
      g.dispose();
      try { ImageIO.write( im, "png", f ); myCursor.setText( "Salvo: " + f.getName() ); }
      catch( IOException ex ) { JOptionPane.showMessageDialog( this, "Erro ao salvar PNG:\n" + ex.getMessage() ); }
    }
    /** Dispersion curve: picks and the maximum at each period */
    void writeCsv( PrintWriter w ) {
      w.println( "# " + myTitle );
      w.println( "# tipo,periodo_s,frequencia_Hz,velocidade_fase_m_s,E" );
      List<double[]> picks = new ArrayList<double[]>( myPicks );
      picks.sort( ( a, b ) -> Double.compare( b[0], a[0] ) );
      for( double[] k : picks ) w.println( String.format( Locale.US, "pick,%.5f,%.5f,%.1f,%.4f", 1 / k[0], k[0], k[1], energy( k[0], k[1], false ) ) );
      for( int j = myImg.freqs.length - 1; j >= 0; j-- ) {
        w.println( String.format( Locale.US, "maximo,%.5f,%.5f,%.1f,%.4f", 1 / myImg.freqs[j], myImg.freqs[j], myImg.vels[myMaxC[j]], myImg.E[myMaxC[j]][j] ) );
      }
    }
    private void saveCsv() {
      File f = ask( "velocidade_periodo", ".csv" );
      if( f == null ) return;
      try( PrintWriter w = new PrintWriter( f, "UTF-8" ) ) { writeCsv( w ); }
      catch( IOException ex ) { JOptionPane.showMessageDialog( this, "Erro ao salvar CSV:\n" + ex.getMessage() ); return; }
      myCursor.setText( "Salvo: " + f.getName() );
    }

    /** Phase-shift energy E at (f, c) */
    private double energy( double f, double c, boolean norm ) {
      double[] fr = myImg.freqs, v = myImg.vels;
      double a = pos( f, fr ), b = pos( c, v );
      int j = cell( a, fr.length ), i = cell( b, v.length );
      double wa = a - j, wb = b - i, r = 0;
      for( int q = 0; q < 2; q++ ) {
        double m = norm ? Math.max( 1e-12, myImg.E[myMaxC[j + q]][j + q] ) : 1.0;
        r += ( q == 0 ? 1 - wa : wa ) * ( myImg.E[i][j + q] * ( 1 - wb ) + myImg.E[i + 1][j + q] * wb ) / m;
      }
      return r;
    }
    /** f-k amplitude 0..1 at (k [1/m], f) */
    private double amp( double k, double f, boolean norm ) {
      double a = pos( f, myFK.freqs ), b = pos( k, myFK.ks );
      int j = cell( a, myFK.freqs.length ), i = cell( b, myFK.ks.length );
      double wa = a - j, wb = b - i, r = 0;
      for( int q = 0; q < 2; q++ ) {
        double m = norm ? Math.max( 1e-12 * myMaxAll, myMaxK[j + q] ) : myMaxAll;
        r += ( q == 0 ? 1 - wa : wa ) * ( myFK.P[j + q][i] * ( 1 - wb ) + myFK.P[j + q][i + 1] * wb ) / m;
      }
      return r;
    }
    /** Fractional index of v in the regular axis ax, clipped to it */
    private static double pos( double v, double[] ax ) {
      return Math.max( 0, Math.min( ax.length - 1, ( v - ax[0] ) / ( ax[ax.length - 1] - ax[0] ) * ( ax.length - 1 ) ) );
    }
    private static int cell( double p, int n ) { return Math.max( 0, Math.min( n - 2, (int)p ) ); }

    //------------------------------------------------------------------
    /** Image with axes; the subclasses give the values, the overlays and the meaning of a point */
    abstract class Plot extends JPanel {
      private static final int ML = 70, MR = 80, MT = 16, MB = 46;
      double x0, x1, y0, y1;                     // axes shown (the frequency ones change with f mín/máx)
      final String xName, yName;
      BufferedImage myBuf;

      Plot( double x0, double x1, double y0, double y1, String xName, String yName ) {
        this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1; this.xName = xName; this.yName = yName;
        MouseAdapter ma = new MouseAdapter() {
          @Override public void mouseMoved( MouseEvent e ) {
            myCursor.setText( inPlot( e ) ? text( xAt( e.getX() ), yAt( e.getY() ) ) : " " );
          }
          @Override public void mouseExited( MouseEvent e ) { myCursor.setText( " " ); }
          @Override public void mouseClicked( MouseEvent e ) { click( e ); }
        };
        addMouseListener( ma );
        addMouseMotionListener( ma );
      }
      abstract double value( double x, double y );           // 0..1
      abstract String text( double x, double y );
      abstract double[] toPick( double x, double y );        // {f, c} or null
      abstract double[] fromPick( double f, double c );      // {x, y}
      abstract void overlay( Graphics2D g );

      int pw() { return Math.max( 20, getWidth() - ML - MR ); }
      int ph() { return Math.max( 20, getHeight() - MT - MB ); }
      double xAt( int px ) { return x0 + ( px - ML + 0.5 ) / pw() * ( x1 - x0 ); }
      double yAt( int py ) { return y1 - ( py - MT + 0.5 ) / ph() * ( y1 - y0 ); }
      int px( double x ) { return ML + (int)Math.round( Math.max( -1e4, Math.min( 1e4, ( x - x0 ) / ( x1 - x0 ) ) ) * pw() ); }
      int py( double y ) { return MT + (int)Math.round( Math.max( -1e4, Math.min( 1e4, ( y1 - y ) / ( y1 - y0 ) ) ) * ph() ); }
      private boolean inPlot( MouseEvent e ) {
        return e.getX() >= ML && e.getX() < ML + pw() && e.getY() >= MT && e.getY() < MT + ph();
      }
      private void click( MouseEvent e ) {
        if( !inPlot( e ) ) return;
        if( myDraw.isSelected() && this == myPlotFK ) {
          if( SwingUtilities.isRightMouseButton( e ) ) {
            double[] best = null;
            double bd = 15 * 15;
            for( double[] q : myLine.pts ) for( int s : new int[]{ 1, -1 } ) {
              double dx = px( s * 1000 * q[0] ) - e.getX(), dy = py( q[1] ) - e.getY();
              if( dx*dx + dy*dy < bd ) { bd = dx*dx + dy*dy; best = q; }
            }
            if( best != null ) myLine.pts.remove( best );
          }
          else {
            double k = Math.abs( xAt( e.getX() ) ) / 1000, f = yAt( e.getY() );
            if( k > 0 && f > 0 ) myLine.pts.add( new double[]{ k, f } );
          }
          Frame.this.repaint();
          return;
        }
        if( SwingUtilities.isRightMouseButton( e ) ) {
          double[] best = null;
          double bd = 15 * 15;
          for( double[] k : myPicks ) {
            double[] q = fromPick( k[0], k[1] );
            double dx = px( q[0] ) - e.getX(), dy = py( q[1] ) - e.getY();
            if( dx*dx + dy*dy < bd ) { bd = dx*dx + dy*dy; best = k; }
          }
          if( best != null ) myPicks.remove( best );
        }
        else {
          double[] k = toPick( xAt( e.getX() ), yAt( e.getY() ) );
          if( k != null ) myPicks.add( k );
        }
        Frame.this.repaint();
      }
      void dot( Graphics2D g, double x, double y ) { g.fillOval( px( x ) - 2, py( y ) - 2, 4, 4 ); }

      @Override
      protected void paintComponent( Graphics g0 ) {
        super.paintComponent( g0 );
        Graphics2D g = (Graphics2D)g0;
        int pw = pw(), ph = ph();
        g.setColor( Color.white );
        g.fillRect( 0, 0, getWidth(), getHeight() );
        g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
        g.setFont( g.getFont().deriveFont( Font.PLAIN, 11f ) );
        FontMetrics fm = g.getFontMetrics();
        if( myBuf == null || myBuf.getWidth() != pw || myBuf.getHeight() != ph ) {
          myBuf = new BufferedImage( pw, ph, BufferedImage.TYPE_INT_RGB );
          for( int i = 0; i < pw; i++ ) for( int j = 0; j < ph; j++ ) {
            double v = scale( value( xAt( ML + i ), yAt( MT + j ) ) );
            myBuf.setRGB( i, j, myLut[(int)Math.round( 255 * Math.max( 0, Math.min( 1, v ) ) )] );
          }
        }
        g.drawImage( myBuf, ML, MT, null );
        java.awt.Shape clip = g.getClip();
        g.clipRect( ML, MT, pw, ph );
        overlay( g );
        g.setStroke( new BasicStroke( 1.5f ) );
        for( double[] k : myPicks ) {
          double[] q = fromPick( k[0], k[1] );
          int x = px( q[0] ), y = py( q[1] );
          g.setColor( Color.black ); g.drawOval( x - 5, y - 5, 10, 10 );
          g.setColor( Color.magenta ); g.drawLine( x - 4, y, x + 4, y ); g.drawLine( x, y - 4, x, y + 4 );
        }
        g.setClip( clip );
        g.setStroke( new BasicStroke( 1f ) );
        g.setColor( Color.darkGray );
        g.drawRect( ML, MT, pw, ph );
        for( double v : csDispersionFC.ticks( x0, x1, Math.max( 2, pw / 80 ) ) ) {
          String s = csDispersionFC.fmt( v );
          g.drawLine( px( v ), MT + ph, px( v ), MT + ph + 4 );
          g.drawString( s, px( v ) - fm.stringWidth( s ) / 2, MT + ph + 5 + fm.getAscent() );
        }
        g.drawString( xName, ML + ( pw - fm.stringWidth( xName ) ) / 2, MT + ph + 8 + 2 * fm.getHeight() );
        for( double v : csDispersionFC.ticks( y0, y1, Math.max( 2, ph / 40 ) ) ) {
          String s = csDispersionFC.fmt( v );
          g.drawLine( ML - 4, py( v ), ML, py( v ) );
          g.drawString( s, ML - 6 - fm.stringWidth( s ), py( v ) + fm.getAscent() / 2 - 1 );
        }
        Graphics2D gr = (Graphics2D)g.create();
        gr.rotate( -Math.PI / 2 );
        gr.drawString( yName, -( MT + ph / 2 ) - fm.stringWidth( yName ) / 2, 14 );
        gr.dispose();
        int cx = ML + pw + 16, cw = 14;
        for( int y = 0; y < ph; y++ ) {
          g.setColor( new Color( myLut[(int)Math.round( 255.0 * ( ph - 1 - y ) / Math.max( 1, ph - 1 ) )] ) );
          g.drawLine( cx, MT + y, cx + cw, MT + y );
        }
        g.setColor( Color.darkGray );
        g.drawRect( cx, MT, cw, ph );
        for( int i = 0; i <= 4; i++ ) {
          int y = MT + ph - i * ph / 4;
          g.drawLine( cx + cw, y, cx + cw + 3, y );
          g.drawString( myDb.isSelected() ? String.format( Locale.US, "%.0f dB", -30 + 7.5 * i ) : String.format( Locale.US, "%.2f", i / 4.0 ), cx + cw + 5, y + fm.getAscent() / 2 - 1 );
        }
      }
      void dashed( Graphics2D g, Color c ) {
        g.setColor( c );
        g.setStroke( new BasicStroke( 1.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10f, new float[]{ 6f, 4f }, 0f ) );
      }
    }

    private static final Color RED = new Color( 255, 60, 60 ), ORANGE = new Color( 255, 170, 0 );

    /** x = k [1/km], y = f [Hz] */
    final class PlotFK extends Plot {
      PlotFK( double a, double b, double c, double d ) { super( a, b, c, d, "Número de onda k [1/km]", "Frequência [Hz]" ); }
      @Override double value( double x, double y ) { return amp( x / 1000, y, myNormF.isSelected() ); }
      @Override String text( double x, double y ) {
        double k = Math.abs( x / 1000 );
        return String.format( Locale.US, "k = %.3f 1/km   f = %.3f Hz (T = %.3f s)   %samplitude = %.3f   %s", x, y, 1 / y,
            k > 0 ? String.format( Locale.US, "c = f/k = %.0f m/s   λ = %.0f m   ", y / k, 1 / k ) : "", value( x, y ), x >= 0 ? "lags positivos" : "lags negativos" );
      }
      @Override double[] toPick( double x, double y ) {
        return x == 0 ? null : new double[]{ y, y / Math.abs( x / 1000 ) };
      }
      @Override double[] fromPick( double f, double c ) { return new double[]{ 1000 * f / c, f }; }
      @Override void overlay( Graphics2D g ) {
        double cmin = myImg.vels[0], cmax = myImg.vels[myImg.vels.length - 1];
        int[] signs = myFK.oneSided ? new int[]{ 1 } : new int[]{ 1, -1 };
        if( myShowMax.isSelected() ) {                        // maximum between the two velocities, each side
          g.setColor( Color.white );
          for( int j = 0; j < myFK.freqs.length; j++ ) for( int s : signs ) {
            double f = myFK.freqs[j];
            int best = -1;
            for( int i = 0; i < myFK.ks.length; i++ ) {
              double k = s * myFK.ks[i];
              if( k >= f / cmax && k <= f / cmin && ( best < 0 || myFK.P[j][i] > myFK.P[j][best] ) ) best = i;
            }
            if( best >= 0 ) g.fillRect( px( myFK.ks[best] * 1000 ), py( f ), 2, 2 );   // small: the ridge stays visible
          }
        }
        drawLine( this, g, true );
        if( !myLimits.isSelected() ) return;
        for( int s : signs ) {
          dashed( g, ORANGE );
          for( double c : new double[]{ cmin, cmax } ) {
            g.drawLine( px( s * 1000 * y0 / c ), py( y0 ), px( s * 1000 * y1 / c ), py( y1 ) );
          }
          if( myImg.dx > 0 ) {
            dashed( g, RED );
            g.drawLine( px( s * 500 / myImg.dx ), py( y0 ), px( s * 500 / myImg.dx ), py( y1 ) );
          }
        }
      }
    }

    /** x = period [s], y = phase velocity [m/s] */
    final class PlotT extends Plot {
      PlotT( double a, double b, double c, double d ) { super( a, b, c, d, "Período [s]", "Velocidade de fase [m/s]" ); }
      private double top() {
        double m = 0;
        for( int j = 0; j < myMaxC.length; j++ ) m = Math.max( m, myImg.E[myMaxC[j]][j] );
        return m > 0 ? m : 1;
      }
      private final double myTop = top();
      @Override double value( double x, double y ) {
        return myNormF.isSelected() ? energy( 1 / x, y, true ) : energy( 1 / x, y, false ) / myTop;
      }
      @Override String text( double x, double y ) {
        int j = (int)Math.round( pos( 1 / x, myImg.freqs ) );
        return String.format( Locale.US, "T = %.3f s (f = %.3f Hz)   c = %.0f m/s   λ = %.0f m   E = %.3f   (máximo neste T: %.0f m/s, E = %.3f)",
            x, 1 / x, y, y * x, energy( 1 / x, y, false ), myImg.vels[myMaxC[j]], myImg.E[myMaxC[j]][j] );
      }
      @Override double[] toPick( double x, double y ) { return new double[]{ 1 / x, y }; }
      @Override double[] fromPick( double f, double c ) { return new double[]{ 1 / f, c }; }
      @Override void overlay( Graphics2D g ) {
        if( myShowMax.isSelected() ) {
          g.setColor( Color.white );
          for( int j = 0; j < myImg.freqs.length; j++ ) dot( g, 1 / myImg.freqs[j], myImg.vels[myMaxC[j]] );
        }
        drawLine( this, g, false );
        if( !myLimits.isSelected() ) return;
        dashed( g, RED );
        if( myImg.dx > 0 ) curve( g, 2 * myImg.dx );
        dashed( g, ORANGE );
        curve( g, myImg.dmax );
      }
      /** c = wavelength / T */
      private void curve( Graphics2D g, double wavelength ) {
        java.awt.geom.Path2D path = new java.awt.geom.Path2D.Double();
        for( int i = 0; i <= 300; i++ ) {
          double t = x0 + i / 300.0 * ( x1 - x0 );
          if( i == 0 ) path.moveTo( px( t ), py( wavelength / t ) ); else path.lineTo( px( t ), py( wavelength / t ) );
        }
        g.draw( path );
      }
    }
  }
}
