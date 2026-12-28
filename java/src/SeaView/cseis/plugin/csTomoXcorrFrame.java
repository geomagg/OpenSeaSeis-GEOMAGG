/* Tomography: window of the cross-correlation of all node pairs of a subarray and the supergather
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BorderLayout;
import java.awt.Component;
import java.awt.Cursor;
import java.awt.FlowLayout;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.Insets;
import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.function.Consumer;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JComponent;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JProgressBar;
import javax.swing.JScrollPane;
import javax.swing.JTextArea;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;

/**
 * Tomografia &gt; Correlação dos pares e supergather: reads a subarray file, correlates every pair of nodes
 * of the chosen subarray ({@link csTomoXcorr}) and writes the results to a folder; the supergather is
 * opened in SeaView for the FK separation and the f-c picking of the reference curve.
 */
public final class csTomoXcorrFrame extends JFrame {
  private static csTomoXcorrFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  private final Consumer<File> myOpener;
  private File mySubFile, myDataDir;
  private final List<csTomo.Subarray> mySubs = new ArrayList<csTomo.Subarray>();
  private long mySubTime;
  private final Map<Long,csTomo.Node> myNodes = new HashMap<Long,csTomo.Node>();
  private volatile boolean myStop;
  private Thread myThread;

  private final JTextField fFile = new JTextField( 40 ), fOut = new JTextField( 40 );
  private final JComboBox<String> cSub = new JComboBox<String>();
  private final JLabel lInfo = new JLabel( " " );
  private final JTextField fT0 = new JTextField( "0", 7 ), fT1 = new JTextField( "0", 7 );
  private final JTextField fWin = new JTextField( "600", 6 ), fOver = new JTextField( "0", 4 );
  private final JTextField fFmin = new JTextField( "0.05", 5 ), fFmax = new JTextField( "1.5", 5 );
  private final JComboBox<String> cNorm = new JComboBox<String>( csPluginInterferometria.NORMS );
  private final JTextField fRam = new JTextField( "5", 4 );
  private final JCheckBox bWhite = new JCheckBox( "Branqueamento espectral", true );
  private final JTextField fLag = new JTextField( "0", 5 );
  private final JTextField fDx = new JTextField( "100", 5 ), fDmin = new JTextField( "0", 5 );
  private final JCheckBox bFill = new JCheckBox( "Preencher classes vazias, buracos até [m]:", true );
  private final JTextField fGap = new JTextField( "600", 5 ), fMinFold = new JTextField( "3", 3 );
  private final JTextField fCmin = new JTextField( "200", 5 ), fCmax = new JTextField( "5000", 5 ), fPad = new JTextField( "3", 4 );
  private final JProgressBar bar = new JProgressBar();
  private final JTextArea log = new JTextArea( 10, 70 );
  private final JButton bRun = new JButton( "Calcular" ), bStop = new JButton( "Parar" );
  private final JButton bOpenSG = new JButton( "Abrir supergather" ), bOpenPairs = new JButton( "Abrir pares (soma)" ), bOpenTwo = new JButton( "Abrir pares (2 lados)" );

  /** Opens (or brings to front) the window; opener opens a .cseis file in SeaView */
  public static void showFrame( Component parent, Consumer<File> opener ) {
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoXcorrFrame( opener );
      ourFrame.setLocationRelativeTo( parent );
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoXcorrFrame( Consumer<File> opener ) {
    super( "SW Inversion — correlação dos pares e supergather" );
    myOpener = opener;
    setDefaultCloseOperation( DISPOSE_ON_CLOSE );

    JPanel p = new JPanel( new GridBagLayout() );
    p.setBorder( BorderFactory.createEmptyBorder( 6, 6, 6, 6 ) );
    int r = 0;
    JButton bFile = new JButton( "Escolher..." ), bOut = new JButton( "Escolher..." );
    r = row( p, r, "Arquivo de subarranjos:", fFile, bFile );
    r = row( p, r, "Subarranjo:", cSub, lInfo );
    r = sep( p, r, "Correlação" );
    r = row( p, r, "Trecho do dado [s] (0 0 = tudo):", pair( fT0, new JLabel( "a" ), fT1 ), null );
    r = row( p, r, "Janela para empilhar [s] / sobreposição [%]:", pair( fWin, new JLabel( "/" ), fOver ), null );
    r = row( p, r, "Frequência [Hz]:", pair( fFmin, new JLabel( "a" ), fFmax ), null );
    r = row( p, r, "Normalização temporal:", pair( cNorm, new JLabel( "janela da média móvel [s]" ), fRam ), bWhite );
    r = row( p, r, "Lag máximo [s] (0 = automático):", fLag, new JLabel( "automático = maior distância / 200 m/s + 10 s" ) );
    r = sep( p, r, "Supergather" );
    r = row( p, r, "Classe de offset [m] / distância mínima [m]:", pair( fDx, new JLabel( "/" ), fDmin ), pair( bFill, fGap, pair( new JLabel( " fold mín.:" ), fMinFold, null ) ) );
    r = sep( p, r, "QC dos pares (janela de sinal: d/c máx − folga ... d/c mín + folga)" );
    r = row( p, r, "c mín / c máx [m/s], folga [s]:", pair( fCmin, new JLabel( "/" ), fCmax ), pair( new JLabel( "folga" ), fPad, null ) );
    r = sep( p, r, "Saída" );
    r = row( p, r, "Pasta de saída:", fOut, bOut );

    String tipT = "Trecho comum a todos os nodes, em segundos desde a primeira amostra. 0 a 0 = o dado todo";
    fT0.setToolTipText( tipT ); fT1.setToolTipText( tipT );
    fWin.setToolTipText( "Cada janela é correlacionada e as correlações são somadas (ex.: 600 s = 10 min)" );
    fFmin.setToolTipText( "Scholte em LIBRA: ~0.05 a 1.5 Hz" );
    fDx.setToolTipText( "Largura das classes de distância do supergather. Menor que o espaçamento dos nodes reduz o aliasing no FK" );
    fDmin.setToolTipText( "Pares mais próximos que isto ficam fora do supergather" );
    bFill.setToolTipText( "O FK precisa de offsets regulares: classes sem par entre duas classes com pares recebem a interpolação linear (cabeçalho interp = 1, fold = 0), só se as duas estiverem a no máximo esta distância. Buracos maiores ficam zerados" );
    fGap.setToolTipText( bFill.getToolTipText() );
    fMinFold.setToolTipText( "Classes com menos pares que isto são tratadas como vazias: um ou dois pares não empilham o ruído e aparecem como traços tremidos no supergather" );
    cNorm.setSelectedIndex( 1 );

    JPanel buttons = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bHelp = new JButton( "Ajuda" ), bClose = new JButton( "Fechar" );
    for( JButton b : new JButton[]{ bRun, bStop, bOpenSG, bOpenPairs, bOpenTwo, bHelp, bClose } ) buttons.add( b );
    bStop.setEnabled( false );
    setOpenButtons();

    log.setEditable( false );
    log.setLineWrap( true );
    log.setWrapStyleWord( true );
    JPanel south = new JPanel( new BorderLayout( 4, 4 ) );
    south.add( buttons, BorderLayout.NORTH );
    south.add( bar, BorderLayout.CENTER );
    bar.setStringPainted( true );
    bar.setString( " " );

    JPanel all = new JPanel( new BorderLayout( 4, 4 ) );
    JPanel top = new JPanel( new BorderLayout( 4, 4 ) );
    top.add( p, BorderLayout.CENTER );
    top.add( south, BorderLayout.SOUTH );
    all.add( top, BorderLayout.NORTH );
    all.add( new JScrollPane( log ), BorderLayout.CENTER );
    setContentPane( all );

    bFile.addActionListener( e -> chooseFile() );
    bOut.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fOut.getText().isEmpty() ? null : new File( fOut.getText() ).getParentFile() );
      fc.setFileSelectionMode( JFileChooser.DIRECTORIES_ONLY );
      if( fc.showSaveDialog( this ) == JFileChooser.APPROVE_OPTION ) { fOut.setText( fc.getSelectedFile().getPath() ); setOpenButtons(); }
    } );
    fFile.addActionListener( e -> loadFile( new File( fFile.getText().trim() ) ) );
    fOut.addActionListener( e -> setOpenButtons() );
    cSub.addActionListener( e -> subChanged() );
    bRun.addActionListener( e -> run() );
    bStop.addActionListener( e -> myStop = true );
    bOpenSG.addActionListener( e -> open( "supergather.cseis" ) );
    bOpenPairs.addActionListener( e -> open( "pares_soma.cseis" ) );
    bOpenTwo.addActionListener( e -> open( "pares.cseis" ) );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );
    bClose.addActionListener( e -> dispose() );

    lInfo.setText( "000 nodes, 00 linhas, 00000 pares, abertura 00.0 km, 00 não encontrados na pasta" );
    pack();
    setMinimumSize( getPreferredSize() );
    lInfo.setText( " " );
    String f = PREFS.get( "file", "" );
    if( !f.isEmpty() && new File( f ).isFile() ) loadFile( new File( f ) );
  }

  //------------------------------------------------------------------
  private void chooseFile() {
    File d0 = new File( PREFS.get( "dir", "." ) );
    if( csTomo.isDated( d0 ) && csTomo.resultsDir( d0 ).isDirectory() ) d0 = csTomo.resultsDir( d0 );   // LINHAS/<data>/SUPERGATHER
    JFileChooser fc = new JFileChooser( mySubFile != null ? mySubFile.getParentFile() : d0 );
    fc.setDialogTitle( "Arquivo de subarranjos (pasta datada: SUPERGATHER/<arranjo>/subarranjo.txt)" );
    if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) loadFile( fc.getSelectedFile() );
  }

  /** Reads the subarray file, then the headers of the data folder (in the background) */
  private void loadFile( File f ) {
    csTomo.Loaded L;
    try { L = csTomo.load( f ); }
    catch( Exception e ) { error( "Não foi possível ler " + f + ":\n" + e.getMessage() ); return; }
    if( L.subs.isEmpty() ) { error( "O arquivo não tem subarranjos: " + f ); return; }
    mySubFile = f;
    mySubTime = f.lastModified();
    fFile.setText( f.getPath() );
    myDataDir = L.dataDir != null ? L.dataDir : f.getParentFile();
    mySubs.clear();
    mySubs.addAll( L.subs );
    myNodes.clear();
    cSub.removeAllItems();
    for( csTomo.Subarray s : mySubs ) cSub.addItem( s.name );
    lInfo.setText( "lendo os cabeçalhos de " + myDataDir + " ..." );
    bRun.setEnabled( false );
    File dir = myDataDir;
    new Thread( () -> {
      List<String> err = new ArrayList<String>();
      List<csTomo.Line> lines = csTomo.scanFolder( dir, null, err );
      SwingUtilities.invokeLater( () -> {
        for( csTomo.Line l : lines ) for( csTomo.Node n : l.nodes ) myNodes.put( n.key(), n );
        if( !err.isEmpty() ) append( "Erros lendo a pasta: " + err );
        bRun.setEnabled( true );
        subChanged();
      } );
    } ).start();
  }

  private csTomo.Subarray currentSub() {
    int i = cSub.getSelectedIndex();
    return ( i >= 0 && i < mySubs.size() ) ? mySubs.get( i ) : null;
  }
  private List<csTomo.Node> currentNodes( List<String> missing ) {
    List<csTomo.Node> out = new ArrayList<csTomo.Node>();
    csTomo.Subarray s = currentSub();
    if( s == null ) return out;
    for( long k : s.keys ) {
      csTomo.Node n = myNodes.get( k );
      if( n != null ) out.add( n );
      else if( missing != null ) missing.add( "L" + ( k / 1000000L ) + " rcv " + ( k % 1000000L ) );
    }
    return out;
  }
  private void subChanged() {
    csTomo.Subarray s = currentSub();
    if( s == null || myDataDir == null ) return;
    List<String> miss = new ArrayList<String>();
    List<csTomo.Node> nodes = currentNodes( miss );
    double[] st = csTomo.stats( nodes );
    int n = nodes.size();
    lInfo.setText( String.format( Locale.US, "%d nodes, %d linhas, %d pares, abertura %.1f km%s", n, (int)st[0], n * ( n - 1 ) / 2, st[1] / 1000.0,
        miss.isEmpty() ? "" : ", " + miss.size() + " não encontrados na pasta" ) );
    fOut.setText( new File( csTomo.resultsDir( myDataDir ), safe( s.name ) ).getPath() );
    setOpenButtons();
    fit();
  }
  /** Grows the window to its preferred size (texts change after the subarray file is read) */
  private void fit() {
    java.awt.Dimension pr = getPreferredSize(), cur = getSize();
    if( pr.width > cur.width || pr.height > cur.height ) setSize( Math.max( pr.width, cur.width ), Math.max( pr.height, cur.height ) );
    setMinimumSize( new java.awt.Dimension( Math.min( pr.width, 900 ), Math.min( pr.height, 600 ) ) );
  }
  private static String safe( String s ) {
    String t = s.trim().replaceAll( "[^A-Za-z0-9._-]+", "_" );
    return t.isEmpty() ? "subarranjo" : t;
  }
  private void setOpenButtons() {
    File d = new File( fOut.getText().trim() );
    bOpenSG.setEnabled( new File( d, "supergather.cseis" ).isFile() );
    bOpenPairs.setEnabled( new File( d, "pares_soma.cseis" ).isFile() );
    bOpenTwo.setEnabled( new File( d, "pares.cseis" ).isFile() );
  }
  private void open( String name ) {
    File f = new File( fOut.getText().trim(), name );
    if( !f.isFile() ) { error( "Arquivo não encontrado: " + f ); return; }
    if( myOpener != null ) myOpener.accept( f );
  }

  //------------------------------------------------------------------
  /** The subarray file was saved again (e.g. a node removed in the selection window): re-read it, keeping the chosen subarray */
  private void reloadIfChanged() {
    if( mySubFile == null || mySubFile.lastModified() == mySubTime ) return;
    try {
      csTomo.Loaded L = csTomo.load( mySubFile );
      if( L.subs.isEmpty() ) return;
      String name = currentSub() != null ? currentSub().name : null;
      mySubTime = mySubFile.lastModified();
      mySubs.clear();
      mySubs.addAll( L.subs );
      cSub.removeAllItems();
      int sel = 0;
      for( int i = 0; i < mySubs.size(); i++ ) { cSub.addItem( mySubs.get( i ).name ); if( mySubs.get( i ).name.equals( name ) ) sel = i; }
      cSub.setSelectedIndex( sel );
      append( "Arquivo de subarranjos mudou desde que foi lido: relido (" + mySubFile.getName() + ")" );
    }
    catch( Exception e ) { append( "Não foi possível reler " + mySubFile + ": " + e.getMessage() ); }
  }

  private void run() {
    reloadIfChanged();
    csTomo.Subarray s = currentSub();
    if( s == null ) { error( "Escolha o arquivo de subarranjos e o subarranjo" ); return; }
    List<String> miss = new ArrayList<String>();
    List<csTomo.Node> nodes = currentNodes( miss );
    if( nodes.size() < 2 ) { error( "O subarranjo precisa de pelo menos 2 nodes encontrados na pasta" ); return; }
    csTomoXcorr.Params p = new csTomoXcorr.Params();
    try {
      p.t0 = num( fT0, "início do trecho" ); p.t1 = num( fT1, "fim do trecho" );
      p.winLen = num( fWin, "janela" ); p.overlap = num( fOver, "sobreposição" );
      p.fmin = num( fFmin, "frequência mínima" ); p.fmax = num( fFmax, "frequência máxima" );
      p.tempNorm = cNorm.getSelectedIndex(); p.ramWin = num( fRam, "janela da média móvel" );
      p.whiten = bWhite.isSelected();
      p.maxLag = num( fLag, "lag máximo" );
      p.dx = num( fDx, "classe de offset" ); p.dmin = num( fDmin, "distância mínima" );
      p.fillGaps = bFill.isSelected(); p.maxGap = num( fGap, "buraco máximo" ); p.minFold = (int)num( fMinFold, "fold mínimo" );
      p.qcCmin = num( fCmin, "c mín" ); p.qcCmax = num( fCmax, "c máx" ); p.qcPad = num( fPad, "folga" );
    }
    catch( NumberFormatException e ) { error( e.getMessage() ); return; }
    if( p.winLen <= 0 || p.dx <= 0 || p.fmax <= p.fmin || p.qcCmin <= 0 || p.qcCmax <= p.qcCmin ) {
      error( "Confira: janela > 0, classe de offset > 0, fmax > fmin, 0 < c mín < c máx" ); return;
    }
    File out = new File( fOut.getText().trim() );
    if( new File( out, "pares.cseis" ).exists() &&
        JOptionPane.showConfirmDialog( this, "A pasta já tem resultados:\n" + out + "\nSobrescrever?", "SW Inversion", JOptionPane.OK_CANCEL_OPTION ) != JOptionPane.OK_OPTION ) return;
    if( !miss.isEmpty() ) append( "Atenção: " + miss.size() + " node(s) do subarranjo não estão na pasta: " + miss );

    myStop = false;
    bRun.setEnabled( false ); bStop.setEnabled( true );
    setCursor( Cursor.getPredefinedCursor( Cursor.WAIT_CURSOR ) );
    append( String.format( Locale.US, "--- %s: %d nodes, %d pares", s.name, nodes.size(), nodes.size() * ( nodes.size() - 1 ) / 2 ) );
    String subName = s.name;
    File subFile = mySubFile;
    if( csTomo.isDated( myDataDir ) ) {
      // the arranjo keeps its node list in its own folder (subarranjo.txt), whatever file it was read from
      File own = new File( out, csTomo.SUB_FILE );
      if( subFile == null || !own.getAbsoluteFile().equals( subFile.getAbsoluteFile() ) ) {
        try { out.mkdirs(); csTomo.save( own, myDataDir, java.util.Collections.singletonList( s ), myNodes ); subFile = own; }
        catch( Exception e ) { error( "Não foi possível gravar " + own + ":\n" + e.getMessage() ); return; }
      }
    }
    final File subFileW = subFile;
    myThread = new Thread( () -> {
      long t0 = System.nanoTime();
      String msg;
      boolean ok = false;
      try {
        csTomoXcorr.Result res = csTomoXcorr.run( nodes, p, ( what, done, total ) -> {
          SwingUtilities.invokeLater( () -> { bar.setMaximum( Math.max( 1, total ) ); bar.setValue( done ); bar.setString( what + " (" + done + "/" + total + ")" ); } );
          return !myStop;
        } );
        SwingUtilities.invokeLater( () -> bar.setString( "Gravando..." ) );
        csTomoXcorr.write( out, res, p, subName, subFileW );
        PREFS.put( "tomoDir", out.getPath() );
        msg = summary( res, out, ( System.nanoTime() - t0 ) / 1e9 );
        ok = true;
      }
      catch( InterruptedException e ) { msg = "Interrompido."; }
      catch( Throwable e ) { msg = "Erro: " + e.getMessage(); }
      String fmsg = msg;
      boolean fok = ok;
      SwingUtilities.invokeLater( () -> {
        append( fmsg );
        bar.setValue( 0 ); bar.setString( fok ? "Pronto" : " " );
        bRun.setEnabled( true ); bStop.setEnabled( false );
        setCursor( Cursor.getDefaultCursor() );
        setOpenButtons();
        if( fok ) open( "supergather.cseis" );
      } );
    }, "tomo-xcorr" );
    myThread.start();
  }

  private static String summary( csTomoXcorr.Result r, File out, double sec ) {
    int np = r.pairs.size();
    double[] snr = new double[np];
    int good = 0;
    for( int i = 0; i < np; i++ ) { snr[i] = r.pairs.get( i ).snr; if( snr[i] >= 5 ) good++; }
    Arrays.sort( snr );
    int filled = 0, interp = 0;
    for( int k = 0; k < r.fold.length; k++ ) { if( r.fold[k] > 0 ) filled++; else if( r.interp[k] ) interp++; }
    StringBuilder b = new StringBuilder();
    b.append( String.format( Locale.US, "%d pares em %.1f s. %d janelas de %.0f s, lag máximo %.0f s, dt %.0f ms.%n",
        np, sec, r.nWindows, r.winSamples * r.dt, r.nl * r.dt, r.dt * 1000 ) );
    b.append( String.format( Locale.US, "SNR: mediana %.1f, %d pares (%.0f%%) com SNR >= 5.%n", np > 0 ? snr[np / 2] : 0.0, good, np > 0 ? 100.0 * good / np : 0.0 ) );
    b.append( String.format( Locale.US, "Supergather: %d classes de %.0f m, %d com pares, %d interpoladas.%n", r.fold.length, r.dx, filled, interp ) );
    for( String w : r.warnings ) b.append( "Aviso: " ).append( w ).append( '\n' );
    b.append( "Gravado em " ).append( out ).append( ":\n  supergather.cseis, pares_soma.cseis (lados somados), pares.cseis (2 lados, lag 0 no meio), pares.txt (QC), parametros.txt\n" );
    b.append( "Próximo passo: no supergather, Plugins > FK (separar Scholte e onda guiada) e Dispersão f-c: pique a Scholte e Exportar CSV como referencia.csv nesta pasta; depois SW Inversion > Pick automático da Scholte nos pares." );
    return b.toString();
  }

  //------------------------------------------------------------------
  private void append( String s ) {
    log.append( s + "\n" );
    log.setCaretPosition( log.getDocument().getLength() );
  }
  private void error( String s ) {
    JOptionPane.showMessageDialog( this, s, "SW Inversion", JOptionPane.WARNING_MESSAGE );
  }
  private static double num( JTextField f, String what ) {
    try { return Double.parseDouble( f.getText().trim().replace( ',', '.' ) ); }
    catch( NumberFormatException e ) { throw new NumberFormatException( "Valor inválido em " + what + ": " + f.getText() ); }
  }
  private static JPanel pair( JComponent a, JComponent m, JComponent b ) {
    JPanel p = new JPanel( new FlowLayout( FlowLayout.LEFT, 4, 0 ) );
    if( a != null ) p.add( a );
    if( m != null ) p.add( m );
    if( b != null ) p.add( b );
    return p;
  }
  private static int row( JPanel p, int r, String label, JComponent c1, JComponent c2 ) {
    GridBagConstraints g = new GridBagConstraints();
    g.insets = new Insets( 2, 4, 2, 4 );
    g.anchor = GridBagConstraints.WEST;
    g.gridy = r;
    g.gridx = 0; p.add( new JLabel( label ), g );
    g.gridx = 1; p.add( c1, g );
    if( c2 != null ) { g.gridx = 2; p.add( c2, g ); }
    return r + 1;
  }
  private static int sep( JPanel p, int r, String title ) {
    GridBagConstraints g = new GridBagConstraints();
    g.insets = new Insets( 8, 4, 2, 4 );
    g.anchor = GridBagConstraints.WEST;
    g.gridx = 0; g.gridy = r; g.gridwidth = 3;
    JLabel l = new JLabel( "<html><b>" + title + "</b></html>" );
    p.add( l, g );
    return r + 1;
  }
}
