/* Tomography: window of the section along a line (c(x, f) and Vs(x, z))
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BasicStroke;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Cursor;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GridLayout;
import java.awt.RenderingHints;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.geom.Line2D;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JComboBox;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JProgressBar;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;

/** Tomografia &gt; Seção ao longo da linha: runs {@link csTomoLine} and shows c(x, f), Vs(x, z) and the chosen cell */
public final class csTomoLineFrame extends JFrame {
  private static csTomoLineFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  private final JTextField fDir = new JTextField( 36 ), fModel = new JTextField( 36 );
  private final JTextField fDx = new JTextField( "500", 5 ), fSig = new JTextField( "3", 4 ), fSm = new JTextField( "1", 4 ), fDamp = new JTextField( "10", 4 ), fHits = new JTextField( "5", 4 );
  private final JTextField fIt = new JTextField( "15", 4 ), fAlpha = new JTextField( "0.1", 4 ), fMinF = new JTextField( "4", 4 ), fZmax = new JTextField( "0", 5 );
  private final JComboBox<String> cVs = new JComboBox<String>( new String[]{ "Vs [m/s]", "Vs − Vs 1D [%]" } );
  private final JLabel lInfo = new JLabel( " " );
  private final JProgressBar bar = new JProgressBar();
  private final JButton bTomo = new JButton( "1. Tomografia c(x, f)" ), bInv = new JButton( "2. Inverter Vs nas células" ), bStop = new JButton( "Parar" );
  private final JButton bSave = new JButton( "Salvar resultados" ), bPng = new JButton( "Salvar PNG" );

  private csTomoLine.Data myData;
  private csTomoLine.StartModel myStart;
  private csTomoLine.Section mySec;
  private csTomoLine.Params myParams;
  private int mySel = -1;
  private final AtomicBoolean myStop = new AtomicBoolean();
  private final CPanel pC = new CPanel();
  private final VsPanel pVs = new VsPanel();
  private final CurvePanel pCurve = new CurvePanel();
  private final ProfPanel pProf = new ProfPanel();
  private final JPanel myPlots;

  public static void showFrame( Component parent ) {
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoLineFrame();
      ourFrame.setLocationRelativeTo( parent );
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoLineFrame() {
    super( "SW Tomografia — seção ao longo da linha: c(x, f) e Vs(x, z)" );
    setDefaultCloseOperation( DISPOSE_ON_CLOSE );
    JPanel r1 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bDir = new JButton( "Escolher..." ), bMod = new JButton( "Escolher..." ), bLoad = new JButton( "Ler" ), bHelp = new JButton( "Ajuda" );
    r1.add( new JLabel( "Pasta do subarranjo:" ) ); r1.add( fDir ); r1.add( bDir );
    r1.add( new JLabel( "  Modelo inicial (CSV da Inversão Vs):" ) ); r1.add( fModel ); r1.add( bMod ); r1.add( bLoad );
    JPanel r2 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    r2.add( new JLabel( "Tomografia: célula [m]" ) ); r2.add( fDx ); r2.add( new JLabel( "erro dos dados [%]" ) ); r2.add( fSig );
    r2.add( new JLabel( "suavização [%]" ) ); r2.add( fSm ); r2.add( new JLabel( "amortecimento [%]" ) ); r2.add( fDamp );
    r2.add( new JLabel( "mín. pares por célula" ) ); r2.add( fHits ); r2.add( bTomo );
    JPanel r3 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    r3.add( new JLabel( "Inversão: iterações" ) ); r3.add( fIt ); r3.add( new JLabel( "suavização" ) ); r3.add( fAlpha );
    r3.add( new JLabel( "mín. frequências" ) ); r3.add( fMinF ); r3.add( bInv ); r3.add( bStop );
    r3.add( new JLabel( "   Cor:" ) ); r3.add( cVs ); r3.add( new JLabel( "prof. máx. [m] (0 = modelo)" ) ); r3.add( fZmax );
    r3.add( bSave ); r3.add( bPng ); r3.add( bHelp );
    JPanel r4 = new JPanel( new BorderLayout( 6, 0 ) );
    r4.add( lInfo, BorderLayout.CENTER );
    bar.setPreferredSize( new Dimension( 260, 20 ) );
    bar.setStringPainted( true );
    bar.setString( " " );
    r4.add( bar, BorderLayout.EAST );
    r4.setBorder( BorderFactory.createEmptyBorder( 0, 6, 4, 6 ) );
    JPanel top = new JPanel( new GridLayout( 4, 1 ) );
    top.add( r1 ); top.add( r2 ); top.add( r3 ); top.add( r4 );

    fDx.setToolTipText( "Largura das células ao longo da linha. Menor que o espaçamento dos nodes não traz resolução nova" );
    fSig.setToolTipText( "Erro esperado de cada medida de par (relativo): pesa os dados" );
    fSm.setToolTipText( "Variação esperada da curvatura de c entre células vizinhas: menor = seção mais lisa" );
    fDamp.setToolTipText( "Tamanho esperado da perturbação em relação à referência: menor = mais perto da referência onde há poucos dados" );
    fHits.setToolTipText( "Células cruzadas por menos pares que isto ficam sem valor naquela frequência" );
    fAlpha.setToolTipText( "Suavização vertical da inversão de Vs (a mesma da janela Inverter Vs)" );
    fMinF.setToolTipText( "Células com menos frequências que isto não são invertidas" );

    myPlots = new JPanel( new GridLayout( 2, 2, 4, 4 ) );
    myPlots.add( pC ); myPlots.add( pCurve ); myPlots.add( pVs ); myPlots.add( pProf );
    JPanel all = new JPanel( new BorderLayout( 4, 4 ) );
    all.add( top, BorderLayout.NORTH );
    all.add( myPlots, BorderLayout.CENTER );
    setContentPane( all );

    bDir.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fDir.getText().isEmpty() ? null : new File( fDir.getText() ) );
      fc.setFileSelectionMode( JFileChooser.DIRECTORIES_ONLY );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) { setDir( fc.getSelectedFile() ); load(); }
    } );
    bMod.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fDir.getText().isEmpty() ? null : new File( fDir.getText() ) );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) { fModel.setText( fc.getSelectedFile().getPath() ); load(); }
    } );
    bLoad.addActionListener( e -> load() );
    fDir.addActionListener( e -> { setDir( new File( fDir.getText().trim() ) ); load(); } );
    bTomo.addActionListener( e -> runTomo() );
    bInv.addActionListener( e -> runInv() );
    bStop.addActionListener( e -> myStop.set( true ) );
    bSave.addActionListener( e -> save() );
    bPng.addActionListener( e -> savePng() );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );
    cVs.addActionListener( e -> repaintAll() );
    fZmax.addActionListener( e -> repaintAll() );
    bStop.setEnabled( false );
    bInv.setEnabled( false );
    cVs.setSelectedIndex( 1 );

    setSize( 1600, 1050 );
    String d = PREFS.get( "tomoDir", "" );
    if( !d.isEmpty() ) { setDir( new File( d ) ); load(); }
  }

  private void setDir( File d ) {
    fDir.setText( d.getPath() );
    File m = new File( d, "inversao_vs.csv" );
    if( m.isFile() ) fModel.setText( m.getPath() );
  }

  private void load() {
    File dir = new File( fDir.getText().trim() );
    try { myData = csTomoLine.readPairs( dir ); }
    catch( Exception e ) { lInfo.setText( e.getMessage() ); myData = null; return; }
    myStart = null;
    String ms = "";
    if( !fModel.getText().trim().isEmpty() ) {
      try {
        myStart = csTomoLine.readModel( new File( fModel.getText().trim() ) );
        fAlpha.setText( fmt( myStart.alpha ) );
        ms = String.format( Locale.US, "  |  modelo inicial: lâmina %.0f m, %d camadas até %.0f m", myStart.model.hw, myStart.model.n(), csInversionVs.depth( myStart.model ) );
      }
      catch( Exception e ) { ms = "  |  " + e.getMessage(); }
    }
    PREFS.put( "tomoDir", dir.getPath() );
    mySec = null; mySel = -1;
    lInfo.setText( String.format( Locale.US, "Dados: %s (%d pares, %d frequências %.3f-%.3f Hz)%s%s", myData.file.getName(), myData.pairs.size(), myData.f.length,
        myData.f[0], myData.f[myData.f.length - 1], myData.file.getName().contains( "_qc" ) ? "" : " — sem QC salvo", ms ) );
    bInv.setEnabled( false );
    setTitle( "SW Tomografia — seção ao longo da linha — " + dir.getName() );
    runTomo();
  }

  private csTomoLine.Params params() {
    csTomoLine.Params p = new csTomoLine.Params();
    p.dx = num( fDx ); p.sigma = num( fSig ) / 100; p.smooth = num( fSm ) / 100; p.damp = num( fDamp ) / 100;
    p.minHits = (int)num( fHits ); p.minFreqs = (int)num( fMinF );
    if( p.dx <= 0 || p.sigma <= 0 || p.smooth <= 0 || p.damp <= 0 ) throw new NumberFormatException( "Célula, erro, suavização e amortecimento devem ser > 0" );
    return p;
  }

  private void runTomo() {
    if( myData == null ) { load(); if( myData == null ) return; }
    try { myParams = params(); }
    catch( NumberFormatException e ) { error( e.getMessage() ); return; }
    mySec = csTomoLine.tomography( myData, myParams );
    if( mySel >= mySec.nc ) mySel = -1;
    double r0 = 0, r1 = 0; int n = 0;
    for( int g = 0; g < mySec.f.length; g++ ) if( mySec.nData[g] > 1 ) { r0 += mySec.rmsBefore[g] * mySec.rmsBefore[g] * mySec.nData[g]; r1 += mySec.rmsAfter[g] * mySec.rmsAfter[g] * mySec.nData[g]; n += mySec.nData[g]; }
    bar.setString( String.format( Locale.US, "tempos dos pares: RMS %.1f%% (ref.) → %.1f%%", 100 * Math.sqrt( r0 / Math.max( 1, n ) ), 100 * Math.sqrt( r1 / Math.max( 1, n ) ) ) );
    if( mySec.maxOff > myParams.dx ) lInfo.setText( lInfo.getText() + String.format( Locale.US, "  |  ATENÇÃO: nodes até %.0f m fora do eixo (subarranjo não é uma linha)", mySec.maxOff ) );
    bInv.setEnabled( myStart != null );
    repaintAll();
  }

  private void runInv() {
    if( mySec == null || myStart == null ) { error( "Rode a tomografia e escolha o modelo inicial (CSV salvo pela janela Inverter Vs)" ); return; }
    csInversionVs.Settings s = new csInversionVs.Settings();
    s.smoothChange = true;
    try { s.iters = (int)num( fIt ); s.alpha = num( fAlpha ); myParams = params(); }
    catch( NumberFormatException e ) { error( e.getMessage() ); return; }
    myStop.set( false );
    bInv.setEnabled( false ); bTomo.setEnabled( false ); bStop.setEnabled( true );
    setCursor( Cursor.getPredefinedCursor( Cursor.WAIT_CURSOR ) );
    csTomoLine.Section sec = mySec;
    csTomoLine.Params p = myParams;
    new Thread( () -> {
      long t0 = System.nanoTime();
      csTomoLine.invert( sec, myStart, s, p, ( d, t ) -> {
        SwingUtilities.invokeLater( () -> { bar.setMaximum( t ); bar.setValue( d ); bar.setString( "Inversão: célula " + d + " de " + t ); repaintAll(); } );
        return !myStop.get();
      }, myStop );
      double sec2 = ( System.nanoTime() - t0 ) / 1e9;
      SwingUtilities.invokeLater( () -> {
        int ni = 0; double rr = 0;
        for( int k = 0; k < sec.nc; k++ ) if( sec.vs[k] != null ) { ni++; rr += sec.rmsInv[k] * sec.rmsInv[k]; }
        bar.setValue( 0 );
        bar.setString( myStop.get() ? "Interrompido" : String.format( Locale.US, "%d células invertidas em %.0f s, RMS médio %.1f%%", ni, sec2, ni > 0 ? 100 * Math.sqrt( rr / ni ) : 0.0 ) );
        bInv.setEnabled( true ); bTomo.setEnabled( true ); bStop.setEnabled( false );
        setCursor( Cursor.getDefaultCursor() );
        repaintAll();
      } );
    }, "tomo-linha" ).start();
  }

  private void save() {
    if( mySec == null ) return;
    try {
      File dir = new File( fDir.getText().trim() );
      csTomoLine.write( dir, mySec, myParams, myData, myStart );
      bar.setString( "Gravado: secao_c.txt" + ( mySec.vs != null ? ", secao_vs.txt" : "" ) );
    }
    catch( Exception e ) { error( "Erro ao salvar: " + e.getMessage() ); }
  }
  private void savePng() {
    JFileChooser fc = new JFileChooser( new File( fDir.getText().trim() ) );
    fc.setSelectedFile( new File( fDir.getText().trim(), "secao_linha.png" ) );
    if( fc.showSaveDialog( this ) != JFileChooser.APPROVE_OPTION ) return;
    BufferedImage im = new BufferedImage( myPlots.getWidth(), myPlots.getHeight(), BufferedImage.TYPE_INT_RGB );
    Graphics2D g = im.createGraphics();
    myPlots.paint( g );
    g.dispose();
    try { javax.imageio.ImageIO.write( im, "png", fc.getSelectedFile() ); bar.setString( "PNG gravado" ); }
    catch( Exception e ) { error( "Erro ao gravar PNG: " + e.getMessage() ); }
  }

  private void repaintAll() { pC.repaint(); pVs.repaint(); pCurve.repaint(); pProf.repaint(); }
  private void select( int k ) { mySel = k; repaintAll(); }
  private void error( String s ) { JOptionPane.showMessageDialog( this, s, "SW Tomografia", JOptionPane.WARNING_MESSAGE ); }
  private static double num( JTextField f ) {
    try { return Double.parseDouble( f.getText().trim().replace( ',', '.' ) ); }
    catch( NumberFormatException e ) { throw new NumberFormatException( "Valor inválido: " + f.getText() ); }
  }
  private static String fmt( double v ) { return csTomoQCFrame.fmt( v ); }

  //------------------------------------------------------------------
  static Color diverging( double t ) {   // -1 red (slow) .. 0 light gray .. +1 blue (fast)
    t = Math.max( -1, Math.min( 1, t ) );
    double a = Math.abs( t );
    int[] e = ( t < 0 ) ? new int[]{ 200, 20, 30 } : new int[]{ 25, 75, 200 };
    return new Color( (int)( 235 + a * ( e[0] - 235 ) ), (int)( 235 + a * ( e[1] - 235 ) ), (int)( 235 + a * ( e[2] - 235 ) ) );
  }
  static Color rainbow( double t ) {     // 0 red (slow) .. 1 blue (fast)
    double[][] st = { { 0.65, 0.0, 0.15 }, { 0.96, 0.43, 0.26 }, { 1.0, 0.88, 0.55 }, { 0.67, 0.85, 0.91 }, { 0.27, 0.46, 0.71 }, { 0.19, 0.21, 0.58 } };
    t = Math.max( 0, Math.min( 1, t ) ) * ( st.length - 1 );
    int i = Math.min( st.length - 2, (int)t );
    double w = t - i;
    return new Color( (float)( st[i][0] + w * ( st[i+1][0] - st[i][0] ) ), (float)( st[i][1] + w * ( st[i+1][1] - st[i][1] ) ), (float)( st[i][2] + w * ( st[i+1][2] - st[i][2] ) ) );
  }

  /** Base for the plots: axes in data units, linear */
  private abstract class Plot extends JPanel {
    double x0, x1, y0, y1;
    final int L = 70, R = 90, T = 30, B = 45;
    Plot() { setBackground( Color.white ); }
    int px( double x ) { return L + (int)Math.round( ( x - x0 ) / ( x1 - x0 ) * ( getWidth() - L - R ) ); }
    int py( double y ) { return T + (int)Math.round( ( y1 - y ) / ( y1 - y0 ) * ( getHeight() - T - B ) ); }
    double wx( int p ) { return x0 + ( p - L ) * ( x1 - x0 ) / ( getWidth() - L - R ); }
    void frame( Graphics2D g, String title, String xl, String yl ) {
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      g.setColor( Color.black );
      g.drawRect( L, T, getWidth() - L - R, getHeight() - T - B );
      Font f = g.getFont();
      g.setFont( f.deriveFont( Font.BOLD ) );
      g.drawString( title, L, T - 10 );
      g.setFont( f );
      for( double t : csTomoQCFrame.ticks( x0, x1 ) ) { int x = px( t ); g.drawLine( x, getHeight() - B, x, getHeight() - B + 4 ); String s = fmt( t ); g.drawString( s, x - g.getFontMetrics().stringWidth( s ) / 2, getHeight() - B + 17 ); }
      for( double t : csTomoQCFrame.ticks( y0, y1 ) ) { int y = py( t ); g.drawLine( L - 4, y, L, y ); String s = fmt( t ); g.drawString( s, L - 6 - g.getFontMetrics().stringWidth( s ), y + 5 ); }
      g.drawString( xl, L + ( getWidth() - L - R ) / 2 - g.getFontMetrics().stringWidth( xl ) / 2, getHeight() - 8 );
      Graphics2D g2 = (Graphics2D)g.create();
      g2.rotate( -Math.PI / 2 );
      g2.drawString( yl, -( T + ( getHeight() - T - B ) / 2 ) - g.getFontMetrics().stringWidth( yl ) / 2, 16 );
      g2.dispose();
    }
    void colorbar( Graphics2D g, String label, double lo, double hi, java.util.function.DoubleFunction<Color> cm ) {
      int x = getWidth() - R + 18, y = T, h = getHeight() - T - B;
      for( int i = 0; i < h; i++ ) { g.setColor( cm.apply( 1.0 - (double)i / h ) ); g.fillRect( x, y + i, 16, 1 ); }
      g.setColor( Color.black );
      g.drawRect( x, y, 16, h );
      g.drawString( fmt( Math.round( hi ) ), x + 20, y + 10 );
      g.drawString( fmt( Math.round( lo ) ), x + 20, y + h );
      g.drawString( label, x - 6, y - 6 );
    }
    void cellMarker( Graphics2D g ) {
      if( mySel < 0 || mySec == null ) return;
      g.setColor( Color.black );
      g.setStroke( new BasicStroke( 2f ) );
      int a = px( mySec.xmin + mySel * mySec.dx ), b = px( mySec.xmin + ( mySel + 1 ) * mySec.dx );
      g.drawRect( a, T, b - a, getHeight() - T - B );
      g.setStroke( new BasicStroke( 1f ) );
    }
    void nodes( Graphics2D g ) {
      g.setColor( Color.black );
      for( double s : mySec.nodeS ) { int x = px( s ); g.fillPolygon( new int[]{ x - 4, x + 4, x }, new int[]{ T - 7, T - 7, T }, 3 ); }
    }
    MouseAdapter clicker() {
      return new MouseAdapter() {
        @Override public void mouseClicked( MouseEvent e ) {
          if( mySec == null ) return;
          int k = (int)Math.floor( ( wx( e.getX() ) - mySec.xmin ) / mySec.dx );
          if( k >= 0 && k < mySec.nc ) select( k );
        }
      };
    }
  }

  /** c(x, f): colour = c / c_ref - 1 */
  private final class CPanel extends Plot {
    CPanel() { addMouseListener( clicker() ); }
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( mySec == null ) { g.drawString( "Leia a pasta do subarranjo", 20, 30 ); return; }
      double df = mySec.f.length > 1 ? mySec.f[1] - mySec.f[0] : 0.02;
      x0 = mySec.xmin; x1 = mySec.xmax; y0 = mySec.f[0] - df / 2; y1 = mySec.f[mySec.f.length - 1] + df / 2;
      double amp = 0.10;
      for( int k = 0; k < mySec.nc; k++ ) for( int gg = 0; gg < mySec.f.length; gg++ ) {
        double c = mySec.c[k][gg];
        int xa = px( mySec.xmin + k * mySec.dx ), xb = px( mySec.xmin + ( k + 1 ) * mySec.dx ), ya = py( mySec.f[gg] + df / 2 ), yb = py( mySec.f[gg] - df / 2 );
        if( Double.isNaN( c ) ) { g.setColor( Color.white ); g.fillRect( xa, ya, xb - xa, yb - ya ); continue; }
        g.setColor( diverging( ( c / myData.ref[gg] - 1 ) / amp ) );
        g.fillRect( xa, ya, xb - xa + 1, yb - ya + 1 );
        if( mySel == k ) { g.setColor( Color.black ); g.drawString( String.format( Locale.US, "%.0f", c ), xa + 2, ( ya + yb ) / 2 + 5 ); }
      }
      frame( g, "Velocidade de fase c(x, f): c / c_ref − 1  (vermelho = lento, azul = rápido)", "distância ao longo da linha [m]  (x = 0 no 1º node)", "frequência [Hz]" );
      colorbar( g, "%", -100 * amp, 100 * amp, t -> diverging( 2 * t - 1 ) );
      nodes( g );
      cellMarker( g );
    }
  }

  private double zmaxPlot() {
    double z = 0;
    try { z = num( fZmax ); } catch( Exception e ) { /* 0 */ }
    if( z <= 0 && myStart != null ) z = csInversionVs.depth( myStart.model ) * 1.1;
    return z > 0 ? z : 3000;
  }
  private static double vsAt( csScholte.Model m, double z ) {
    double zz = 0;
    for( int i = 0; i < m.n(); i++ ) { if( z < zz + m.h[i] ) return m.b[i]; zz += m.h[i]; }
    return m.b[m.n()];
  }
  /** Approximate depth of sensitivity of the cell: lambda_max / 2 of its data */
  private double zSens( int k ) {
    double l = 0;
    for( int gg = 0; gg < mySec.f.length; gg++ ) if( !Double.isNaN( mySec.c[k][gg] ) ) l = Math.max( l, mySec.c[k][gg] / mySec.f[gg] );
    return l / 2;
  }

  /** Vs(x, z) */
  private final class VsPanel extends Plot {
    VsPanel() { addMouseListener( clicker() ); }
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( mySec == null || mySec.vs == null ) { g.drawString( "Vs(x, z): clique em \"2. Inverter Vs nas células\"", 20, 30 ); return; }
      double zm = zmaxPlot();
      x0 = mySec.xmin; x1 = mySec.xmax; y0 = -zm; y1 = 0;
      boolean rel = cVs.getSelectedIndex() == 1;
      double lo = Double.MAX_VALUE, hi = 0;
      for( csScholte.Model m : mySec.vs ) if( m != null ) for( double b : m.b ) { lo = Math.min( lo, b ); hi = Math.max( hi, b ); }
      if( lo > hi ) return;
      double dz = zm / 300;
      for( int k = 0; k < mySec.nc; k++ ) {
        csScholte.Model m = mySec.vs[k];
        if( m == null ) continue;
        int xa = px( mySec.xmin + k * mySec.dx ), xb = px( mySec.xmin + ( k + 1 ) * mySec.dx );
        for( double z = 0; z < zm; z += dz ) {
          double v = vsAt( m, z + dz / 2 );
          Color c = rel ? diverging( ( v / vsAt( myStart.model, z + dz / 2 ) - 1 ) / 0.2 ) : rainbow( ( v - lo ) / Math.max( 1, hi - lo ) );
          g.setColor( c );
          int ya = py( -z ), yb = py( -( z + dz ) );
          g.fillRect( xa, ya, xb - xa + 1, yb - ya + 1 );
        }
        // depth of sensitivity
        double zs = zSens( k );
        if( zs < zm ) {
          g.setColor( new Color( 255, 255, 255, 150 ) );
          g.fillRect( xa, py( -zs ), xb - xa + 1, py( -zm ) - py( -zs ) + 1 );
          g.setColor( Color.darkGray );
          g.drawLine( xa, py( -zs ), xb, py( -zs ) );
        }
      }
      frame( g, String.format( Locale.US, "Vs(x, z) abaixo do fundo do mar %s  (esmaecido: abaixo de λ_máx/2, pouca sensibilidade)", rel ? "— diferença ao Vs 1D da linha" : "" ),
             "distância ao longo da linha [m]", "profundidade [m]" );
      // y labels are negative depths: redraw positive
      if( rel ) colorbar( g, "%", -20, 20, t -> diverging( 2 * t - 1 ) );
      else colorbar( g, "m/s", lo, hi, t -> rainbow( t ) );
      nodes( g );
      cellMarker( g );
    }
    @Override void frame( Graphics2D g, String title, String xl, String yl ) {
      double a = y0, b = y1;
      super.frame( g, title, xl, yl );
      // overwrite the negative labels with positive depths
      g.setColor( Color.white );
      g.fillRect( 0, T - 2, L - 5, getHeight() - T - B + 12 );
      g.setColor( Color.black );
      for( double t : csTomoQCFrame.ticks( a, b ) ) { int y = py( t ); String s = fmt( -t ); g.drawString( s, L - 6 - g.getFontMetrics().stringWidth( s ), y + 5 ); }
      Graphics2D g2 = (Graphics2D)g.create();
      g2.rotate( -Math.PI / 2 );
      g2.drawString( yl, -( T + ( getHeight() - T - B ) / 2 ) - g.getFontMetrics().stringWidth( yl ) / 2, 16 );
      g2.dispose();
    }
  }

  /** c(f) of the chosen cell */
  private final class CurvePanel extends Plot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( mySec == null ) return;
      if( mySel < 0 ) { g.drawString( "Clique numa célula da seção para ver a curva e o perfil", 20, 30 ); return; }
      int k = mySel;
      double df = mySec.f.length > 1 ? mySec.f[1] - mySec.f[0] : 0.02;
      x0 = mySec.f[0] - df; x1 = mySec.f[mySec.f.length - 1] + df;
      double lo = Double.MAX_VALUE, hi = 0;
      for( int gg = 0; gg < mySec.f.length; gg++ ) { lo = Math.min( lo, myData.ref[gg] ); hi = Math.max( hi, myData.ref[gg] ); if( !Double.isNaN( mySec.c[k][gg] ) ) { lo = Math.min( lo, mySec.c[k][gg] ); hi = Math.max( hi, mySec.c[k][gg] ); } }
      y0 = lo * 0.9; y1 = hi * 1.1;
      double[] xy = mySec.xy( mySec.xCell( k ) );
      frame( g, String.format( Locale.US, "Célula %d: x = %.0f m (UTM %.0f, %.0f)%s", k + 1, mySec.xCell( k ), xy[0], xy[1],
             mySec.rmsInv != null && !Double.isNaN( mySec.rmsInv[k] ) ? String.format( Locale.US, ", RMS da inversão %.1f%%", 100 * mySec.rmsInv[k] ) : "" ),
             "frequência [Hz]", "velocidade de fase [m/s]" );
      g.setStroke( new BasicStroke( 1.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 1f, new float[]{ 6f, 4f }, 0f ) );
      g.setColor( Color.gray );
      for( int gg = 1; gg < mySec.f.length; gg++ ) g.draw( new Line2D.Double( px( mySec.f[gg-1] ), py( myData.ref[gg-1] ), px( mySec.f[gg] ), py( myData.ref[gg] ) ) );
      g.setStroke( new BasicStroke( 2f ) );
      if( mySec.cCalc != null && mySec.cCalc[k] != null ) {
        g.setColor( Color.red );
        double[] cc = mySec.cCalc[k];
        for( int gg = 1; gg < mySec.f.length; gg++ ) if( !Double.isNaN( cc[gg-1] ) && !Double.isNaN( cc[gg] ) ) g.draw( new Line2D.Double( px( mySec.f[gg-1] ), py( cc[gg-1] ), px( mySec.f[gg] ), py( cc[gg] ) ) );
      }
      g.setColor( Color.black );
      for( int gg = 0; gg < mySec.f.length; gg++ ) if( !Double.isNaN( mySec.c[k][gg] ) ) {
        int x = px( mySec.f[gg] ), y = py( mySec.c[k][gg] );
        g.fillOval( x - 4, y - 4, 8, 8 );
        g.drawString( String.valueOf( mySec.hits[k][gg] ), x + 5, y - 5 );
      }
      int lx = getWidth() - R - 250, ly = T + 18;
      g.setColor( Color.black ); g.fillOval( lx, ly - 8, 8, 8 ); g.drawString( "tomografia (nº = pares na célula)", lx + 14, ly );
      g.setColor( Color.red ); g.drawLine( lx - 2, ly + 14, lx + 10, ly + 14 ); g.setColor( Color.black ); g.drawString( "modelo Vs da célula", lx + 14, ly + 18 );
      g.setColor( Color.gray ); g.drawLine( lx - 2, ly + 32, lx + 10, ly + 32 ); g.setColor( Color.black ); g.drawString( "referência (supergather)", lx + 14, ly + 36 );
    }
  }

  /** Vs(z) of the chosen cell and the 1D model of the line */
  private final class ProfPanel extends Plot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( mySec == null || mySel < 0 || myStart == null ) return;
      double zm = zmaxPlot();
      csScholte.Model m = mySec.vs != null ? mySec.vs[mySel] : null;
      double hi = 0;
      for( double b : myStart.model.b ) hi = Math.max( hi, b );
      if( m != null ) for( double b : m.b ) hi = Math.max( hi, b );
      x0 = 0; x1 = hi * 1.1; y0 = -zm; y1 = 0;
      super.frame( g, "Vs(z) da célula (vermelho) e Vs 1D da linha (cinza)", "Vs [m/s]", "profundidade [m]" );
      g.setColor( Color.white );
      g.fillRect( 0, T - 2, L - 5, getHeight() - T - B + 12 );
      g.setColor( Color.black );
      for( double t : csTomoQCFrame.ticks( y0, y1 ) ) { int y = py( t ); String s = fmt( -t ); g.drawString( s, L - 6 - g.getFontMetrics().stringWidth( s ), y + 5 ); }
      step( g, myStart.model, Color.gray, zm );
      if( m != null ) step( g, m, Color.red, zm );
      if( m != null ) {
        double zs = zSens( mySel );
        g.setColor( Color.darkGray );
        g.setStroke( new BasicStroke( 1f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 1f, new float[]{ 5f, 4f }, 0f ) );
        g.drawLine( L, py( -zs ), getWidth() - R, py( -zs ) );
        g.drawString( String.format( Locale.US, "λ_máx/2 = %.0f m", zs ), L + 6, py( -zs ) - 4 );
      }
      else g.drawString( mySec.vs == null ? "Vs da célula: clique em \"2. Inverter Vs nas células\"" : "célula não invertida (poucas frequências)", L + 10, T + 20 );
    }
    private void step( Graphics2D g, csScholte.Model m, Color c, double zm ) {
      g.setColor( c );
      g.setStroke( new BasicStroke( 2.5f ) );
      double z = 0;
      for( int i = 0; i <= m.n(); i++ ) {
        double zb = i < m.n() ? Math.min( zm, z + m.h[i] ) : zm;
        g.drawLine( px( m.b[i] ), py( -z ), px( m.b[i] ), py( -zb ) );
        if( i < m.n() ) g.drawLine( px( m.b[i] ), py( -zb ), px( m.b[i + 1] ), py( -zb ) );
        z += i < m.n() ? m.h[i] : 0;
        if( z >= zm ) break;
      }
    }
  }
}
