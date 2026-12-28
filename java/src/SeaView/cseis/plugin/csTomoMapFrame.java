/* Tomography: window of the maps over a block of lines (c(x, y, f) and Vs(x, y, z))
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
import java.awt.Polygon;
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
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JProgressBar;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;

/** Tomografia &gt; Mapas: runs {@link csTomoMap} and shows c(x, y) per frequency, Vs slices/sections and the chosen cell */
public final class csTomoMapFrame extends JFrame {
  private static csTomoMapFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  private final JTextField fDir = new JTextField( 36 ), fModel = new JTextField( 36 );
  private final JTextField fDx = new JTextField( "500", 5 ), fSig = new JTextField( "5", 4 ), fSm = new JTextField( "5", 4 ), fDamp = new JTextField( "10", 4 ), fHits = new JTextField( "5", 4 );
  private final JCheckBox cChk = new JCheckBox( "teste do xadrez:" );
  private final JTextField fChkN = new JTextField( "4", 3 ), fChkA = new JTextField( "5", 3 );
  private final JTextField fIt = new JTextField( "15", 4 ), fAlpha = new JTextField( "0.1", 4 ), fMinF = new JTextField( "4", 4 );
  private final JComboBox<String> cFreq = new JComboBox<String>();
  private final JComboBox<String> cView = new JComboBox<String>( new String[]{ "fatia de Vs na profundidade", "seção ao longo das linhas (u)", "seção transversal às linhas (v)" } );
  private final JComboBox<String> cVs = new JComboBox<String>( new String[]{ "Vs [m/s]", "Vs − Vs 1D [%]" } );
  private final JTextField fZ = new JTextField( "500", 5 ), fZmax = new JTextField( "0", 5 );
  private final JLabel lInfo = new JLabel( " " );
  private final JProgressBar bar = new JProgressBar();
  private final JButton bTomo = new JButton( "1. Tomografia c(x, y, f)" ), bInv = new JButton( "2. Inverter Vs nas células" ), bStop = new JButton( "Parar" );
  private final JButton bSave = new JButton( "Salvar resultados" ), bPng = new JButton( "Salvar PNG" ), bSegy = new JButton( "SEG-Y (OpendTect)..." );

  private csTomoLine.Data myData;
  private csTomoLine.StartModel myStart;
  private csTomoMap.Grid myGrid;
  private csTomoMap.Params myParams;
  private int mySel = -1;
  private final AtomicBoolean myStop = new AtomicBoolean();
  private final MapCPanel pC = new MapCPanel();
  private final VsPanel pVs = new VsPanel();
  private final CurvePanel pCurve = new CurvePanel();
  private final ProfPanel pProf = new ProfPanel();
  private final JPanel myPlots;

  public static void showFrame( Component parent ) {
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoMapFrame();
      ourFrame.setLocationRelativeTo( parent );
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoMapFrame() {
    super( "SW Inversion — mapas do bloco de linhas: c(x, y, f) e Vs(x, y, z)" );
    setDefaultCloseOperation( DISPOSE_ON_CLOSE );
    JPanel r1 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bDir = new JButton( "Escolher..." ), bMod = new JButton( "Escolher..." ), bLoad = new JButton( "Ler" ), bHelp = new JButton( "Ajuda" );
    r1.add( new JLabel( "Pasta do subarranjo:" ) ); r1.add( fDir ); r1.add( bDir );
    r1.add( new JLabel( "  Modelo inicial (CSV da Inversão Vs):" ) ); r1.add( fModel ); r1.add( bMod ); r1.add( bLoad );
    JPanel r2 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    r2.add( new JLabel( "Tomografia: célula [m]" ) ); r2.add( fDx ); r2.add( new JLabel( "erro [%]" ) ); r2.add( fSig );
    r2.add( new JLabel( "suavização [%]" ) ); r2.add( fSm ); r2.add( new JLabel( "amortecimento [%]" ) ); r2.add( fDamp );
    r2.add( new JLabel( "mín. pares" ) ); r2.add( fHits );
    r2.add( cChk ); r2.add( new JLabel( "blocos de" ) ); r2.add( fChkN ); r2.add( new JLabel( "células, ±" ) ); r2.add( fChkA ); r2.add( new JLabel( "%" ) );
    r2.add( bTomo );
    JPanel r3 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    r3.add( new JLabel( "Inversão: iterações" ) ); r3.add( fIt ); r3.add( new JLabel( "suavização" ) ); r3.add( fAlpha );
    r3.add( new JLabel( "mín. frequências" ) ); r3.add( fMinF ); r3.add( bInv ); r3.add( bStop );
    r3.add( bSave ); r3.add( bPng ); r3.add( bSegy ); r3.add( bHelp );
    JPanel r4 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    r4.add( new JLabel( "Mapa c na frequência:" ) ); r4.add( cFreq );
    r4.add( new JLabel( "   Embaixo:" ) ); r4.add( cView ); r4.add( new JLabel( "prof. da fatia [m]" ) ); r4.add( fZ );
    r4.add( new JLabel( "  Cor:" ) ); r4.add( cVs ); r4.add( new JLabel( "prof. máx. [m] (0 = modelo)" ) ); r4.add( fZmax );
    JPanel r5 = new JPanel( new BorderLayout( 6, 0 ) );
    r5.add( lInfo, BorderLayout.CENTER );
    bar.setPreferredSize( new Dimension( 300, 20 ) );
    bar.setStringPainted( true );
    bar.setString( " " );
    r5.add( bar, BorderLayout.EAST );
    r5.setBorder( BorderFactory.createEmptyBorder( 0, 6, 4, 6 ) );
    JPanel top = new JPanel( new GridLayout( 5, 1 ) );
    top.add( r1 ); top.add( r2 ); top.add( r3 ); top.add( r4 ); top.add( r5 );

    fDx.setToolTipText( "Lado das células. Menor que o espaçamento dos nodes e das linhas (~500 m) não traz resolução nova" );
    fSig.setToolTipText( "Erro de cada medida de par (relativo): pesa os dados e é o ruído somado no teste do xadrez. Use o RMS que sobra depois da tomografia (barra à direita), ~5% nos dados de LIBRA" );
    fSm.setToolTipText( "Variação esperada do laplaciano de c entre células vizinhas: menor = mapa mais liso" );
    fDamp.setToolTipText( "Tamanho esperado da perturbação em relação à referência: menor = mais perto da referência onde há poucos dados" );
    fHits.setToolTipText( "Células cruzadas por menos pares que isto ficam sem valor naquela frequência" );
    cChk.setToolTipText( "Troca os dados por tempos sintéticos de um xadrez ±A% com ruído do tamanho do erro (mesmos pares, mesma regularização): onde o xadrez volta, os dados resolvem estruturas desse tamanho" );
    fAlpha.setToolTipText( "Suavização vertical da inversão de Vs (a mesma da janela Inverter Vs)" );
    fMinF.setToolTipText( "Células com menos frequências que isto não são invertidas" );
    fZ.setToolTipText( "Profundidade abaixo do fundo do mar da fatia de Vs" );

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
    bSegy.addActionListener( e -> exportSegy() );
    bSegy.setToolTipText( "Grava Vs(x, y, z) em SEG-Y 3D (profundidade) para OpendTect: vs_3d.sgy (m/s), vs_rel_3d.sgy (% ao Vs 1D) e vs_sens_3d.sgy (1 acima de λ_máx/2)" );
    bPng.addActionListener( e -> savePng() );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );
    cFreq.addActionListener( e -> repaintAll() );
    cView.addActionListener( e -> repaintAll() );
    cVs.addActionListener( e -> repaintAll() );
    fZ.addActionListener( e -> repaintAll() );
    fZmax.addActionListener( e -> repaintAll() );
    bStop.setEnabled( false );
    bInv.setEnabled( false );
    cVs.setSelectedIndex( 1 );

    setSize( 1600, 1080 );
    String d = PREFS.get( "tomoDir", "" ), mo = PREFS.get( "tomoMapModel", "" );
    if( !mo.isEmpty() && new File( mo ).isFile() ) fModel.setText( mo );
    if( !d.isEmpty() ) { setDir( new File( d ) ); load(); }
  }

  /** Colour scales of the maps and sections */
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
        PREFS.put( "tomoMapModel", fModel.getText().trim() );
        fAlpha.setText( fmt( myStart.alpha ) );
        ms = String.format( Locale.US, "  |  modelo inicial: lâmina %.0f m, %d camadas até %.0f m", myStart.model.hw, myStart.model.n(), csInversionVs.depth( myStart.model ) );
        File mf = new File( fModel.getText().trim() ).getAbsoluteFile();
        if( mf.getParentFile() != null && !mf.getParentFile().equals( dir.getAbsoluteFile() ) )
          ms += "  —  ATENÇÃO: modelo de outra pasta (" + mf.getParentFile().getName() + "/" + mf.getName() + "); o Vs − Vs 1D é relativo a ele";
      }
      catch( Exception e ) { ms = "  |  " + e.getMessage(); }
    }
    PREFS.put( "tomoDir", dir.getPath() );
    myGrid = null; mySel = -1;
    int keep = cFreq.getSelectedIndex();
    cFreq.removeAllItems();
    for( double f : myData.f ) cFreq.addItem( String.format( Locale.US, "%.3f Hz", f ) );
    cFreq.setSelectedIndex( keep >= 0 && keep < myData.f.length ? keep : myData.f.length / 3 );
    java.util.Set<Integer> lines = new java.util.TreeSet<Integer>();
    for( int[] id : myData.ids ) { lines.add( id[0] ); lines.add( id[2] ); }
    lInfo.setText( String.format( Locale.US, "Dados: %s (%d pares, %d linhas, %d frequências %.3f-%.3f Hz)%s%s", myData.file.getName(), myData.pairs.size(), lines.size(), myData.f.length,
        myData.f[0], myData.f[myData.f.length - 1], myData.file.getName().contains( "_qc" ) ? "" : " — sem QC salvo", ms ) );
    bInv.setEnabled( false );
    setTitle( "SW Inversion — mapas do bloco — " + dir.getName() );
    runTomo();
  }

  private csTomoMap.Params params() {
    csTomoMap.Params p = new csTomoMap.Params();
    p.dx = num( fDx ); p.sigma = num( fSig ) / 100; p.smooth = num( fSm ) / 100; p.damp = num( fDamp ) / 100;
    p.minHits = (int)num( fHits ); p.minFreqs = (int)num( fMinF );
    p.checker = cChk.isSelected(); p.checkerCells = (int)num( fChkN ); p.checkerAmp = num( fChkA ) / 100;
    if( p.dx <= 0 || p.sigma <= 0 || p.smooth <= 0 || p.damp <= 0 ) throw new NumberFormatException( "Célula, erro, suavização e amortecimento devem ser > 0" );
    return p;
  }

  private void runTomo() {
    if( myData == null ) { load(); if( myData == null ) return; }
    try { myParams = params(); }
    catch( NumberFormatException e ) { error( e.getMessage() ); return; }
    setCursor( Cursor.getPredefinedCursor( Cursor.WAIT_CURSOR ) );
    long t0 = System.nanoTime();
    myGrid = csTomoMap.tomography( myData, myParams );
    setCursor( Cursor.getDefaultCursor() );
    if( mySel >= myGrid.n() ) mySel = -1;
    double r0 = 0, r1 = 0; int n = 0;
    for( int g = 0; g < myGrid.f.length; g++ ) if( myGrid.nData[g] > 1 ) { r0 += myGrid.rmsBefore[g] * myGrid.rmsBefore[g] * myGrid.nData[g]; r1 += myGrid.rmsAfter[g] * myGrid.rmsAfter[g] * myGrid.nData[g]; n += myGrid.nData[g]; }
    int ninv = csTomoMap.countInvertible( myGrid, myParams );
    bar.setString( String.format( Locale.US, "%s RMS %.1f%% → %.1f%%  (%.1f s)", myGrid.checker ? "xadrez:" : "tempos:", 100 * Math.sqrt( r0 / Math.max( 1, n ) ), 100 * Math.sqrt( r1 / Math.max( 1, n ) ), ( System.nanoTime() - t0 ) / 1e9 ) );
    String warn = "";
    if( myGrid.lineSpacing[0] > 0 && myParams.dx < 0.7 * myGrid.lineSpacing[0] ) warn = String.format( Locale.US, "  |  ATENÇÃO: célula menor que o espaçamento das linhas (%.0f m)", myGrid.lineSpacing[0] );
    String base = lInfo.getText().replaceAll( "  \\|  grade.*$", "" );
    lInfo.setText( base + String.format( Locale.US, "  |  grade %d × %d células de %.0f m, %d com curva para inverter%s", myGrid.nu, myGrid.nv, myParams.dx, ninv, warn ) );
    bInv.setEnabled( myStart != null && !myGrid.checker );
    repaintAll();
  }

  private void runInv() {
    if( myGrid == null || myStart == null ) { error( "Rode a tomografia e escolha o modelo inicial (CSV salvo pela janela Inverter Vs)" ); return; }
    if( myGrid.checker ) { error( "Desmarque o teste do xadrez e rode a tomografia com os dados antes de inverter" ); return; }
    csInversionVs.Settings s = new csInversionVs.Settings();
    s.smoothChange = true;
    try { s.iters = (int)num( fIt ); s.alpha = num( fAlpha ); myParams.minFreqs = (int)num( fMinF ); }
    catch( NumberFormatException e ) { error( e.getMessage() ); return; }
    myStop.set( false );
    bInv.setEnabled( false ); bTomo.setEnabled( false ); bStop.setEnabled( true );
    csTomoMap.Grid gr = myGrid;
    csTomoMap.Params p = myParams;
    long t0 = System.nanoTime();
    new Thread( () -> {
      csTomoMap.invert( gr, myStart, s, p, ( d, t ) -> {
        double el = ( System.nanoTime() - t0 ) / 1e9, rest = d > 0 ? el / d * ( t - d ) : 0;
        SwingUtilities.invokeLater( () -> { bar.setMaximum( t ); bar.setValue( d ); bar.setString( String.format( Locale.US, "Inversão: célula %d de %d (falta ~%.0f min)", d, t, rest / 60 ) ); if( d % 10 == 0 ) repaintAll(); } );
        return !myStop.get();
      }, myStop );
      double sec2 = ( System.nanoTime() - t0 ) / 1e9;
      SwingUtilities.invokeLater( () -> {
        int ni = 0; double rr = 0;
        for( int k = 0; k < gr.n(); k++ ) if( gr.vs[k] != null ) { ni++; rr += gr.rmsInv[k] * gr.rmsInv[k]; }
        bar.setValue( 0 );
        bar.setString( String.format( Locale.US, "%s%d células invertidas em %.0f s, RMS médio %.1f%%", myStop.get() ? "Interrompido: " : "", ni, sec2, ni > 0 ? 100 * Math.sqrt( rr / ni ) : 0.0 ) );
        bInv.setEnabled( true ); bTomo.setEnabled( true ); bStop.setEnabled( false );
        repaintAll();
      } );
    }, "tomo-mapa" ).start();
  }

  private void save() {
    if( myGrid == null ) return;
    try {
      File dir = new File( fDir.getText().trim() );
      csTomoMap.write( dir, myGrid, myParams, myData, myStart );
      bar.setString( "Gravado: " + ( myGrid.checker ? "xadrez_mapa_c.txt" : "mapa_c.txt" + ( myGrid.vs != null ? ", mapa_vs.txt" : "" ) ) );
    }
    catch( Exception e ) { error( "Erro ao salvar: " + e.getMessage() ); }
  }
  private void exportSegy() {
    if( myGrid == null || myGrid.vs == null || myGrid.checker || myStart == null ) { error( "Rode a tomografia com os dados (sem o xadrez) e \"2. Inverter Vs nas células\" antes de exportar" ); return; }
    JTextField tz = new JTextField( "10  " + Math.round( zmaxPlot() ), 12 );
    JCheckBox cSmooth = new JCheckBox( "Interpolar Vs na vertical (suave, entre os centros das camadas)", PREFS.getBoolean( "tomoSegySmooth", true ) );
    cSmooth.setToolTipText( "A inversão tem camadas fixas: sem interpolação o volume mostra degraus horizontais nas interfaces, que vêm da parametrização e não dos dados" );
    JPanel pz = new JPanel( new java.awt.GridLayout( 0, 1, 0, 4 ) );
    pz.add( new JLabel( "Intervalo de profundidade dz [m] e profundidade máxima abaixo do fundo [m]:" ) );
    pz.add( tz ); pz.add( cSmooth );
    if( JOptionPane.showConfirmDialog( this, pz, "SEG-Y (OpendTect)", JOptionPane.OK_CANCEL_OPTION, JOptionPane.PLAIN_MESSAGE ) != JOptionPane.OK_OPTION ) return;
    String s = tz.getText();
    boolean smooth = cSmooth.isSelected();
    PREFS.putBoolean( "tomoSegySmooth", smooth );
    double dz, zm;
    try { String[] t = s.trim().replace( ',', '.' ).split( "\\s+" ); dz = Double.parseDouble( t[0] ); zm = t.length > 1 ? Double.parseDouble( t[1] ) : zmaxPlot(); }
    catch( Exception e ) { error( "Valores inválidos: " + s ); return; }
    if( dz <= 0 || zm <= dz || dz > 32 ) { error( "Use 0 < dz ≤ 32 m e profundidade máxima > dz" ); return; }
    File dir = new File( fDir.getText().trim() );
    try {
      String[] names = { "vs_3d.sgy", "vs_rel_3d.sgy", "vs_sens_3d.sgy" };
      for( int mode = 0; mode < 3; mode++ ) csTomoMap.writeSegy( new File( dir, names[mode] ), myGrid, myStart, dz, zm, mode, smooth );
      bar.setString( "Gravado: vs_3d.sgy, vs_rel_3d.sgy, vs_sens_3d.sgy" + ( smooth ? " (Vs interpolado na vertical)" : " (camadas em degraus)" ) );
      JOptionPane.showMessageDialog( this, String.format( Locale.US,
          "Gravados em %s:\n  vs_3d.sgy (Vs, m/s), vs_rel_3d.sgy (Vs − Vs 1D, %%), vs_sens_3d.sgy (1 acima de λ_máx/2)\n\n" +
          "OpendTect (Survey > Import > SEG-Y):\n  inline byte 189, crossline byte 193, X/Y bytes 181/185 (escalar −100)\n" +
          "  domínio Profundidade; amostra = %.0f m (o cabeçalho tem %.0f \"ms\"), início no fundo do mar = %.0f m\n" +
          "  grade %d inlines × %d crosslines, célula %.0f m", dir, dz, dz, myStart.model.hw, myGrid.nv, myGrid.nu, myGrid.dx ), "SEG-Y", JOptionPane.INFORMATION_MESSAGE );
    }
    catch( Exception e ) { error( "Erro ao gravar SEG-Y: " + e.getMessage() ); }
  }
  private void savePng() {
    JFileChooser fc = new JFileChooser( new File( fDir.getText().trim() ) );
    fc.setSelectedFile( new File( fDir.getText().trim(), myGrid != null && myGrid.checker ? "xadrez_mapa.png" : "mapas_bloco.png" ) );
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
  private void error( String s ) { JOptionPane.showMessageDialog( this, s, "SW Inversion", JOptionPane.WARNING_MESSAGE ); }
  private static double num( JTextField f ) {
    try { return Double.parseDouble( f.getText().trim().replace( ',', '.' ) ); }
    catch( NumberFormatException e ) { throw new NumberFormatException( "Valor inválido: " + f.getText() ); }
  }
  private static double numOr( JTextField f, double d ) { try { return num( f ); } catch( Exception e ) { return d; } }
  private static String fmt( double v ) { return csTomoQCFrame.fmt( v ); }
  private int freq() { int g = cFreq.getSelectedIndex(); return myGrid == null ? -1 : Math.max( 0, Math.min( myGrid.f.length - 1, g ) ); }

  private double zmaxPlot() {
    double z = numOr( fZmax, 0 );
    if( z <= 0 && myStart != null ) z = csInversionVs.depth( myStart.model ) * 1.1;
    return z > 0 ? z : 3000;
  }
  private static double vsAt( csScholte.Model m, double z ) {
    double zz = 0;
    for( int i = 0; i < m.n(); i++ ) { if( z < zz + m.h[i] ) return m.b[i]; zz += m.h[i]; }
    return m.b[m.n()];
  }
  private double zSens( int k ) {
    double l = 0;
    for( int gg = 0; gg < myGrid.f.length; gg++ ) if( !Double.isNaN( myGrid.c[k][gg] ) ) l = Math.max( l, myGrid.c[k][gg] / myGrid.f[gg] );
    return l / 2;
  }
  private Color vsColor( double v, double z, double lo, double hi ) {
    return cVs.getSelectedIndex() == 1 ? diverging( ( v / vsAt( myStart.model, z ) - 1 ) / 0.2 ) : rainbow( ( v - lo ) / Math.max( 1, hi - lo ) );
  }
  private double[] vsRange() {
    double lo = Double.MAX_VALUE, hi = 0;
    for( csScholte.Model m : myGrid.vs ) if( m != null ) for( double b : m.b ) { lo = Math.min( lo, b ); hi = Math.max( hi, b ); }
    return new double[]{ lo, hi };
  }

  //------------------------------------------------------------------
  /** Base for the plots */
  private abstract class Plot extends JPanel {
    double x0, x1, y0, y1;
    final int L = 70, R = 90, T = 30, B = 45;
    Plot() { setBackground( Color.white ); }
    int px( double x ) { return L + (int)Math.round( ( x - x0 ) / ( x1 - x0 ) * ( getWidth() - L - R ) ); }
    int py( double y ) { return T + (int)Math.round( ( y1 - y ) / ( y1 - y0 ) * ( getHeight() - T - B ) ); }
    double wx( int p ) { return x0 + ( p - L ) * ( x1 - x0 ) / ( getWidth() - L - R ); }
    double wy( int p ) { return y1 - ( p - T ) * ( y1 - y0 ) / ( getHeight() - T - B ); }
    void frame( Graphics2D g, String title, String xl, String yl, boolean negY ) {
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      g.setColor( Color.black );
      g.drawRect( L, T, getWidth() - L - R, getHeight() - T - B );
      Font f = g.getFont();
      g.setFont( f.deriveFont( Font.BOLD ) );
      g.drawString( title, L, T - 10 );
      g.setFont( f );
      for( double t : csTomoQCFrame.ticks( x0, x1 ) ) { int x = px( t ); g.drawLine( x, getHeight() - B, x, getHeight() - B + 4 ); String s = fmt( t ); g.drawString( s, x - g.getFontMetrics().stringWidth( s ) / 2, getHeight() - B + 17 ); }
      for( double t : csTomoQCFrame.ticks( y0, y1 ) ) { int y = py( t ); g.drawLine( L - 4, y, L, y ); String s = fmt( negY ? -t : t ); g.drawString( s, L - 6 - g.getFontMetrics().stringWidth( s ), y + 5 ); }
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
  }

  /** Map in UTM with equal scales */
  private abstract class MapPlot extends Plot {
    MapPlot() {
      addMouseListener( new MouseAdapter() {
        @Override public void mouseClicked( MouseEvent e ) {
          if( myGrid == null ) return;
          int k = myGrid.cellAt( wx( e.getX() ), wy( e.getY() ) );
          if( k >= 0 ) select( k );
        }
      } );
    }
    void setup() {
      double xa = Double.MAX_VALUE, xb = -Double.MAX_VALUE, ya = Double.MAX_VALUE, yb = -Double.MAX_VALUE;
      for( double[] c : new double[][]{ myGrid.xy( 0, 0 ), myGrid.xy( myGrid.nu * myGrid.dx, 0 ), myGrid.xy( 0, myGrid.nv * myGrid.dx ), myGrid.xy( myGrid.nu * myGrid.dx, myGrid.nv * myGrid.dx ) } ) {
        xa = Math.min( xa, c[0] ); xb = Math.max( xb, c[0] ); ya = Math.min( ya, c[1] ); yb = Math.max( yb, c[1] );
      }
      double w = getWidth() - L - R, h = getHeight() - T - B;
      double sc = Math.max( ( xb - xa ) / w, ( yb - ya ) / h );
      double cx = ( xa + xb ) / 2, cy = ( ya + yb ) / 2;
      x0 = cx - sc * w / 2; x1 = cx + sc * w / 2; y0 = cy - sc * h / 2; y1 = cy + sc * h / 2;
    }
    Polygon cellPoly( int k ) {
      int i = k % myGrid.nu, j = k / myGrid.nu;
      double d = myGrid.dx;
      double[][] c = { myGrid.xy( i * d, j * d ), myGrid.xy( ( i + 1 ) * d, j * d ), myGrid.xy( ( i + 1 ) * d, ( j + 1 ) * d ), myGrid.xy( i * d, ( j + 1 ) * d ) };
      Polygon p = new Polygon();
      for( double[] q : c ) p.addPoint( px( q[0] ), py( q[1] ) );
      return p;
    }
    void overlay( Graphics2D g ) {
      g.setColor( Color.black );
      for( double[] n : myGrid.nodes ) { int x = px( n[0] ), y = py( n[1] ); g.fillOval( x - 2, y - 2, 5, 5 ); }
      // line labels at the first node of each line
      java.util.Map<Integer,double[]> first = new java.util.TreeMap<Integer,double[]>();
      for( double[] n : myGrid.nodes ) { double[] f = first.get( (int)n[2] ); if( f == null || n[3] < f[3] ) first.put( (int)n[2], n ); }
      Font f0 = g.getFont();
      g.setFont( f0.deriveFont( 10f ) );
      for( java.util.Map.Entry<Integer,double[]> e : first.entrySet() ) g.drawString( "L" + e.getKey(), px( e.getValue()[0] ) + 4, py( e.getValue()[1] ) - 4 );
      g.setFont( f0 );
      if( mySel >= 0 ) { g.setStroke( new BasicStroke( 2.5f ) ); g.drawPolygon( cellPoly( mySel ) ); g.setStroke( new BasicStroke( 1f ) ); }
    }
  }

  /** c(x, y) at the chosen frequency */
  private final class MapCPanel extends MapPlot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( myGrid == null ) { g.drawString( "Leia a pasta do subarranjo", 20, 30 ); return; }
      setup();
      int gg = freq();
      double amp = myGrid.checker ? Math.max( 0.02, numOr( fChkA, 5 ) / 100 * 1.5 ) : 0.10;
      for( int k = 0; k < myGrid.n(); k++ ) {
        double c = myGrid.c[k][gg];
        if( Double.isNaN( c ) ) continue;
        g.setColor( diverging( ( c / myData.ref[gg] - 1 ) / amp ) );
        Polygon p = cellPoly( k );
        g.fillPolygon( p ); g.drawPolygon( p );
      }
      if( myGrid.checker ) {    // outline of the true blocks
        g.setColor( new Color( 0, 0, 0, 90 ) );
        int b = Math.max( 1, (int)numOr( fChkN, 4 ) );
        for( int i = 0; i <= myGrid.nu; i += b ) { double[] a = myGrid.xy( i * myGrid.dx, 0 ), c = myGrid.xy( i * myGrid.dx, myGrid.nv * myGrid.dx ); g.drawLine( px( a[0] ), py( a[1] ), px( c[0] ), py( c[1] ) ); }
        for( int j = 0; j <= myGrid.nv; j += b ) { double[] a = myGrid.xy( 0, j * myGrid.dx ), c = myGrid.xy( myGrid.nu * myGrid.dx, j * myGrid.dx ); g.drawLine( px( a[0] ), py( a[1] ), px( c[0] ), py( c[1] ) ); }
      }
      frame( g, myGrid.checker ? String.format( Locale.US, "TESTE DO XADREZ — recuperado a %.3f Hz (λ ≈ %.0f m)", myGrid.f[gg], myData.ref[gg] / myGrid.f[gg] )
                               : String.format( Locale.US, "c / c_ref − 1 a %.3f Hz (λ ≈ %.0f m; vermelho = lento, azul = rápido)", myGrid.f[gg], myData.ref[gg] / myGrid.f[gg] ),
             "UTM x [m]", "UTM y [m]", false );
      colorbar( g, "%", -100 * amp, 100 * amp, t -> diverging( 2 * t - 1 ) );
      overlay( g );
    }
  }

  /** Vs slice, or a vertical section through the chosen cell */
  private final class VsPanel extends MapPlot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( myGrid == null || myGrid.vs == null ) { g.drawString( "Vs(x, y, z): clique em \"2. Inverter Vs nas células\"", 20, 30 ); return; }
      double[] r = vsRange();
      if( r[0] > r[1] ) return;
      boolean rel = cVs.getSelectedIndex() == 1;
      int view = cView.getSelectedIndex();
      if( view == 0 ) {
        setup();
        double z = numOr( fZ, 500 );
        for( int k = 0; k < myGrid.n(); k++ ) {
          csScholte.Model m = myGrid.vs[k];
          if( m == null ) continue;
          Polygon p = cellPoly( k );
          g.setColor( vsColor( vsAt( m, z ), z, r[0], r[1] ) );
          g.fillPolygon( p ); g.drawPolygon( p );
          if( z > zSens( k ) ) { g.setColor( new Color( 255, 255, 255, 150 ) ); g.fillPolygon( p ); }
        }
        frame( g, String.format( Locale.US, "Vs a %.0f m abaixo do fundo%s  (esmaecido: abaixo de λ_máx/2)", z, rel ? " — diferença ao Vs 1D" : "" ), "UTM x [m]", "UTM y [m]", false );
        overlay( g );
      }
      else {
        if( mySel < 0 ) { g.drawString( "Clique numa célula do mapa para escolher onde passa a seção", 20, 30 ); return; }
        boolean alongU = view == 1;
        int si = mySel % myGrid.nu, sj = mySel / myGrid.nu, n = alongU ? myGrid.nu : myGrid.nv;
        double zm = zmaxPlot(), d = myGrid.dx;
        x0 = 0; x1 = n * d; y0 = -zm; y1 = 0;
        double dz = zm / 300;
        for( int q = 0; q < n; q++ ) {
          int k = alongU ? myGrid.cell( q, sj ) : myGrid.cell( si, q );
          csScholte.Model m = myGrid.vs[k];
          if( m == null ) continue;
          int xa = px( q * d ), xb = px( ( q + 1 ) * d );
          for( double z = 0; z < zm; z += dz ) {
            g.setColor( vsColor( vsAt( m, z + dz / 2 ), z + dz / 2, r[0], r[1] ) );
            int ya = py( -z ), yb = py( -( z + dz ) );
            g.fillRect( xa, ya, xb - xa + 1, yb - ya + 1 );
          }
          double zs = zSens( k );
          if( zs < zm ) {
            g.setColor( new Color( 255, 255, 255, 150 ) );
            g.fillRect( xa, py( -zs ), xb - xa + 1, py( -zm ) - py( -zs ) + 1 );
          }
        }
        g.setColor( Color.black );
        g.setStroke( new BasicStroke( 2f ) );
        int q = alongU ? si : sj;
        g.drawRect( px( q * d ), T, px( ( q + 1 ) * d ) - px( q * d ), getHeight() - T - B );
        g.setStroke( new BasicStroke( 1f ) );
        frame( g, String.format( Locale.US, "Vs: seção %s pela célula %d%s  (esmaecido: abaixo de λ_máx/2)", alongU ? "ao longo das linhas" : "transversal às linhas", mySel + 1, rel ? " — diferença ao Vs 1D" : "" ),
               alongU ? "distância ao longo das linhas, u [m]" : "distância transversal, v [m]", "profundidade [m]", true );
      }
      if( rel ) colorbar( g, "%", -20, 20, t -> diverging( 2 * t - 1 ) );
      else colorbar( g, "m/s", r[0], r[1], t -> rainbow( t ) );
    }
  }

  /** c(f) of the chosen cell */
  private final class CurvePanel extends Plot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( myGrid == null ) return;
      if( mySel < 0 ) { g.drawString( "Clique numa célula do mapa para ver a curva e o perfil", 20, 30 ); return; }
      int k = mySel;
      double df = myGrid.f.length > 1 ? myGrid.f[1] - myGrid.f[0] : 0.02;
      x0 = myGrid.f[0] - df; x1 = myGrid.f[myGrid.f.length - 1] + df;
      double lo = Double.MAX_VALUE, hi = 0;
      for( int gg = 0; gg < myGrid.f.length; gg++ ) { lo = Math.min( lo, myData.ref[gg] ); hi = Math.max( hi, myData.ref[gg] ); if( !Double.isNaN( myGrid.c[k][gg] ) ) { lo = Math.min( lo, myGrid.c[k][gg] ); hi = Math.max( hi, myGrid.c[k][gg] ); } }
      y0 = lo * 0.9; y1 = hi * 1.1;
      double[] xy = myGrid.xy( myGrid.uCell( k ), myGrid.vCell( k ) );
      frame( g, String.format( Locale.US, "Célula %d (u %d, v %d; UTM %.0f, %.0f)%s", k + 1, k % myGrid.nu + 1, k / myGrid.nu + 1, xy[0], xy[1],
             myGrid.rmsInv != null && !Double.isNaN( myGrid.rmsInv[k] ) ? String.format( Locale.US, ", RMS da inversão %.1f%%", 100 * myGrid.rmsInv[k] ) : "" ),
             "frequência [Hz]", "velocidade de fase [m/s]", false );
      g.setStroke( new BasicStroke( 1.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 1f, new float[]{ 6f, 4f }, 0f ) );
      g.setColor( Color.gray );
      for( int gg = 1; gg < myGrid.f.length; gg++ ) g.draw( new Line2D.Double( px( myGrid.f[gg-1] ), py( myData.ref[gg-1] ), px( myGrid.f[gg] ), py( myData.ref[gg] ) ) );
      g.setStroke( new BasicStroke( 2f ) );
      if( myGrid.checker ) {
        g.setColor( new Color( 0, 140, 0 ) );
        for( int gg = 1; gg < myGrid.f.length; gg++ ) g.draw( new Line2D.Double( px( myGrid.f[gg-1] ), py( myGrid.cTrue[k][gg-1] ), px( myGrid.f[gg] ), py( myGrid.cTrue[k][gg] ) ) );
      }
      if( myGrid.cCalc != null && myGrid.cCalc[k] != null ) {
        g.setColor( Color.red );
        double[] cc = myGrid.cCalc[k];
        for( int gg = 1; gg < myGrid.f.length; gg++ ) if( !Double.isNaN( cc[gg-1] ) && !Double.isNaN( cc[gg] ) ) g.draw( new Line2D.Double( px( myGrid.f[gg-1] ), py( cc[gg-1] ), px( myGrid.f[gg] ), py( cc[gg] ) ) );
      }
      g.setColor( Color.black );
      for( int gg = 0; gg < myGrid.f.length; gg++ ) if( !Double.isNaN( myGrid.c[k][gg] ) ) {
        int x = px( myGrid.f[gg] ), y = py( myGrid.c[k][gg] );
        g.fillOval( x - 4, y - 4, 8, 8 );
        g.drawString( String.valueOf( myGrid.hits[k][gg] ), x + 5, y - 5 );
      }
      int lx = getWidth() - R - 250, ly = T + 18;
      g.setColor( Color.black ); g.fillOval( lx, ly - 8, 8, 8 ); g.drawString( "tomografia (nº = pares na célula)", lx + 14, ly );
      if( myGrid.checker ) { g.setColor( new Color( 0, 140, 0 ) ); g.drawLine( lx - 2, ly + 14, lx + 10, ly + 14 ); g.setColor( Color.black ); g.drawString( "xadrez verdadeiro", lx + 14, ly + 18 ); }
      else { g.setColor( Color.red ); g.drawLine( lx - 2, ly + 14, lx + 10, ly + 14 ); g.setColor( Color.black ); g.drawString( "modelo Vs da célula", lx + 14, ly + 18 ); }
      g.setColor( Color.gray ); g.drawLine( lx - 2, ly + 32, lx + 10, ly + 32 ); g.setColor( Color.black ); g.drawString( "referência (supergather)", lx + 14, ly + 36 );
    }
  }

  /** Vs(z) of the chosen cell and the 1D model */
  private final class ProfPanel extends Plot {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      if( myGrid == null || mySel < 0 || myStart == null ) return;
      double zm = zmaxPlot();
      csScholte.Model m = myGrid.vs != null ? myGrid.vs[mySel] : null;
      double hi = 0;
      for( double b : myStart.model.b ) hi = Math.max( hi, b );
      if( m != null ) for( double b : m.b ) hi = Math.max( hi, b );
      x0 = 0; x1 = hi * 1.1; y0 = -zm; y1 = 0;
      frame( g, "Vs(z) da célula (vermelho) e Vs 1D (cinza)", "Vs [m/s]", "profundidade [m]", true );
      step( g, myStart.model, Color.gray, zm );
      if( m != null ) {
        step( g, m, Color.red, zm );
        double zs = zSens( mySel );
        g.setColor( Color.darkGray );
        g.setStroke( new BasicStroke( 1f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 1f, new float[]{ 5f, 4f }, 0f ) );
        g.drawLine( L, py( -zs ), getWidth() - R, py( -zs ) );
        g.drawString( String.format( Locale.US, "λ_máx/2 = %.0f m", zs ), L + 6, py( -zs ) - 4 );
      }
      else g.drawString( myGrid.vs == null ? "Vs da célula: clique em \"2. Inverter Vs nas células\"" : "célula não invertida (poucas frequências)", L + 10, T + 20 );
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
