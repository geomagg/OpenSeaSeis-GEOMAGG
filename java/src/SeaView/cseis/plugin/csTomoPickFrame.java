/* Tomography: window of the automatic Scholte phase-velocity pick of every node pair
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
import java.util.Collections;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.function.Consumer;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JCheckBox;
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

/** Tomografia &gt; Pick automático da Scholte (pares): runs {@link csTomoPick} on the pairs of a TOMO folder */
public final class csTomoPickFrame extends JFrame {
  private static csTomoPickFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  private final Consumer<File> myOpener;
  private final JTextField fDir = new JTextField( 40 ), fRef = new JTextField( 40 );
  private final JTextField fFmin = new JTextField( "0", 5 ), fFmax = new JTextField( "0", 5 ), fDf = new JTextField( "0.02", 5 );
  private final JCheckBox bPmf = new JCheckBox( "Filtro casado de fase com a referência, janela ±", true );
  private final JTextField fTw = new JTextField( "5", 4 );
  private final JTextField fTol = new JTextField( "20", 4 ), fWl = new JTextField( "1", 4 ), fSnr = new JTextField( "5", 4 );
  private final JProgressBar bar = new JProgressBar();
  private final JTextArea log = new JTextArea( 14, 80 );
  private final JButton bRun = new JButton( "Calcular" ), bOpenF = new JButton( "Abrir pares filtrados" );

  public static void showFrame( Component parent, Consumer<File> opener ) {
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoPickFrame( opener );
      ourFrame.setLocationRelativeTo( parent );
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoPickFrame( Consumer<File> opener ) {
    super( "SW Inversion — pick automático da Scholte nos pares" );
    myOpener = opener;
    setDefaultCloseOperation( DISPOSE_ON_CLOSE );
    JPanel p = new JPanel( new GridBagLayout() );
    p.setBorder( BorderFactory.createEmptyBorder( 6, 6, 6, 6 ) );
    int r = 0;
    JButton bDir = new JButton( "Escolher..." ), bRef = new JButton( "Escolher..." );
    r = row( p, r, "Pasta do subarranjo (TOMO/...):", fDir, bDir );
    r = row( p, r, "Curva de referência (CSV da Dispersão f-c ou da Inversão Vs):", fRef, bRef );
    r = row( p, r, "Frequência [Hz] (0 0 = faixa da referência), grade:", pair( fFmin, new JLabel( "a" ), fFmax ), pair( new JLabel( "passo" ), fDf, null ) );
    r = row( p, r, "Separação da Scholte:", pair( bPmf, fTw, new JLabel( "s" ) ), null );
    r = row( p, r, "Tolerância à referência [%] / r/λ mínimo / SNR mínimo:", pair( fTol, new JLabel( "/" ), fWl ), pair( new JLabel( "/" ), fSnr, null ) );
    fDir.setToolTipText( "Pasta gravada pela Correlação dos pares (tem pares.cseis)" );
    fRef.setToolTipText( "CSV exportado pela janela Dispersão f-c do supergather (linhas pick,f,c). Também aceita um texto com f e c por linha" );
    fTw.setToolTipText( "Depois de compensar a fase da referência, a Scholte fica perto de t = 0: só |t| <= janela é mantido (tira a onda guiada, mais rápida)" );
    fTol.setToolTipText( "Picks mais longe que isto da referência são descartados (o ramo do J0 é escolhido pela referência)" );
    fWl.setToolTipText( "Distância mínima do par em comprimentos de onda (r >= este valor × c/f)" );
    fSnr.setToolTipText( "Pares com SNR (cabeçalho snr da correlação) menor são ignorados" );

    JPanel buttons = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bHelp = new JButton( "Ajuda" ), bClose = new JButton( "Fechar" ), bQC = new JButton( "QC dos picks..." );
    for( JButton b : new JButton[]{ bRun, bOpenF, bQC, bHelp, bClose } ) buttons.add( b );
    bQC.setToolTipText( "Abre a janela de QC (SW Inversion > QC dos picks dos pares) nesta pasta" );
    bQC.addActionListener( e -> {
      File d = new File( fDir.getText().trim() );
      if( !new File( d, "dispersao_pares.txt" ).isFile() ) { error( "Rode o pick (Calcular) antes do QC" ); return; }
      csTomoQCFrame.showFrame( this, d );
    } );
    log.setEditable( false );
    log.setFont( new java.awt.Font( java.awt.Font.MONOSPACED, java.awt.Font.PLAIN, log.getFont().getSize() ) );
    bar.setStringPainted( true );
    bar.setString( " " );
    JPanel south = new JPanel( new BorderLayout( 4, 4 ) );
    south.add( buttons, BorderLayout.NORTH );
    south.add( bar, BorderLayout.CENTER );
    JPanel top = new JPanel( new BorderLayout( 4, 4 ) );
    top.add( p, BorderLayout.CENTER );
    top.add( south, BorderLayout.SOUTH );
    JPanel all = new JPanel( new BorderLayout( 4, 4 ) );
    all.add( top, BorderLayout.NORTH );
    all.add( new JScrollPane( log ), BorderLayout.CENTER );
    setContentPane( all );

    bDir.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fDir.getText().isEmpty() ? null : new File( fDir.getText() ) );
      fc.setFileSelectionMode( JFileChooser.DIRECTORIES_ONLY );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) setDir( fc.getSelectedFile() );
    } );
    bRef.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fDir.getText().isEmpty() ? null : new File( fDir.getText() ) );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) fRef.setText( fc.getSelectedFile().getPath() );
    } );
    fDir.addActionListener( e -> setDir( new File( fDir.getText().trim() ) ) );
    bRun.addActionListener( e -> run() );
    bOpenF.addActionListener( e -> {
      File f = new File( fDir.getText().trim(), "pares_filtrados.cseis" );
      if( f.isFile() && myOpener != null ) myOpener.accept( f ); else error( "Arquivo não encontrado: " + f );
    } );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );
    bClose.addActionListener( e -> dispose() );

    String d = PREFS.get( "tomoDir", "" );
    if( !d.isEmpty() ) setDir( new File( d ) );
    pack();
    setMinimumSize( getPreferredSize() );
  }

  private void setDir( File d ) {
    fDir.setText( d.getPath() );
    File ref = new File( d, "referencia.csv" ), fc = new File( d, "dispersao_fc.csv" ), inv = new File( d, "inversao_vs.csv" );
    if( ref.isFile() ) fRef.setText( ref.getPath() );
    else if( fc.isFile() ) fRef.setText( fc.getPath() );        // the curve picked in Dispersão f-c of this arranjo
    else if( inv.isFile() ) fRef.setText( inv.getPath() );
    else if( fRef.getText().trim().isEmpty() || !new File( fRef.getText().trim() ).isFile() ) fRef.setText( ref.getPath() );
    bOpenF.setEnabled( new File( d, "pares_filtrados.cseis" ).isFile() );
  }

  private void run() {
    File dir = new File( fDir.getText().trim() ), pairs = new File( dir, "pares.cseis" ), refF = new File( fRef.getText().trim() );
    if( !pairs.isFile() ) { error( "Não encontrei " + pairs + "\nRode antes SW Inversion > Correlação dos pares e supergather." ); return; }
    if( !refF.isFile() ) { error( "Curva de referência não encontrada:\n" + refF + "\n\nNo supergather: Plugins > Dispersão f-c, pique a Scholte e Exportar CSV..." ); return; }
    csTomoPick.Ref ref;
    csTomoPick.Params p = new csTomoPick.Params();
    try {
      ref = csTomoPick.readRef( refF );
      p.fmin = num( fFmin, "frequência mínima" ); p.fmax = num( fFmax, "frequência máxima" ); p.df = num( fDf, "passo da grade" );
      p.pmf = bPmf.isSelected(); p.tw = num( fTw, "janela do filtro casado" );
      p.tol = num( fTol, "tolerância" ) / 100.0; p.minWl = num( fWl, "r/λ mínimo" ); p.minSnr = num( fSnr, "SNR mínimo" );
    }
    catch( Exception e ) { error( e.getMessage() ); return; }
    if( p.df <= 0 || p.tol <= 0 || p.tw <= 0 ) { error( "Passo da grade, tolerância e janela devem ser > 0" ); return; }
    PREFS.put( "tomoDir", dir.getPath() );
    bRun.setEnabled( false );
    setCursor( Cursor.getPredefinedCursor( Cursor.WAIT_CURSOR ) );
    log.append( String.format( Locale.US, "--- %s, referência %s (%d picks, %.3f-%.3f Hz)%n", dir.getName(), refF.getName(), ref.f.length, ref.fmin(), ref.fmax() ) );
    File rp = refF.getAbsoluteFile().getParentFile();
    if( rp != null && !rp.equals( dir.getAbsoluteFile() ) )
      log.append( "ATENÇÃO: a referência é de outra pasta (" + refF.getAbsolutePath() + "); a deste arranjo seria " + new File( dir, "dispersao_fc.csv" ) + "\n" );
    new Thread( () -> {
      String msg;
      try {
        csTomoPick.Result res = csTomoPick.run( pairs, ref, p, ( d, t ) -> {
          SwingUtilities.invokeLater( () -> { bar.setMaximum( t ); bar.setValue( d ); bar.setString( "Pares " + d + "/" + t ); } );
          return true;
        } );
        csTomoPick.write( dir, res, p, refF );
        msg = summary( res, dir );
      }
      catch( Throwable e ) { msg = "Erro: " + e.getMessage(); }
      String m = msg;
      SwingUtilities.invokeLater( () -> {
        log.append( m + "\n" );
        log.setCaretPosition( log.getDocument().getLength() );
        bar.setValue( 0 ); bar.setString( " " );
        bRun.setEnabled( true );
        setCursor( Cursor.getDefaultCursor() );
        bOpenF.setEnabled( new File( dir, "pares_filtrados.cseis" ).isFile() );
      } );
    }, "tomo-pick" ).start();
  }

  private static String summary( csTomoPick.Result r, File dir ) {
    int withP = 0, nPick = 0;
    Map<String,Integer> skip = new TreeMap<String,Integer>();
    for( csTomoPick.PairPick pp : r.pairs ) {
      if( !pp.cross.isEmpty() ) withP++;
      nPick += pp.cross.size();
      if( !pp.skipped.isEmpty() ) skip.merge( pp.skipped, 1, Integer::sum );
    }
    StringBuilder b = new StringBuilder();
    b.append( String.format( Locale.US, "%d pares, %d com picks, %d picks (cruzamentos de zero aceitos). Faixa %.3f-%.3f Hz.%n", r.pairs.size(), withP, nPick, r.fmin, r.fmax ) );
    if( !skip.isEmpty() ) b.append( "Pares sem picks: " ).append( skip ).append( '\n' );
    b.append( "  f [Hz]  pares  mediana  ref   p10   p90  [m/s]\n" );
    for( int g = 0; g < r.freqs.length; g++ ) {
      List<Double> v = new ArrayList<Double>();
      for( csTomoPick.PairPick pp : r.pairs ) if( pp.grid != null && !Double.isNaN( pp.grid[g] ) ) v.add( pp.grid[g] );
      if( v.isEmpty() ) continue;
      Collections.sort( v );
      b.append( String.format( Locale.US, "  %6.3f  %5d  %7.0f %5.0f %5.0f %5.0f%n", r.freqs[g], v.size(), v.get( v.size() / 2 ), r.ref.at( r.freqs[g] ),
          v.get( v.size() / 10 ), v.get( Math.min( v.size() - 1, v.size() * 9 / 10 ) ) ) );
    }
    double[][] sec = csTomoPick.asymBySector( r );
    boolean any = false;
    for( double v : sec[1] ) if( v > 0 ) any = true;
    if( any ) {
      b.append( "Assimetria causal x acausal da Scholte (filtro casado; 0 = simétrico, + = a energia chega dessa direção):\n " );
      for( int k = 0; k < 12; k++ ) b.append( String.format( Locale.US, " %d°:%s", 30 * k + 15, Double.isNaN( sec[0][k] ) ? "—" : String.format( Locale.US, "%+.2f", sec[0][k] ) ) );
      b.append( '\n' );
    }
    b.append( "Gravado em " + dir + ": dispersao_pares.txt (c na grade, um par por linha), picks_pares.txt (cada cruzamento), pares_filtrados.cseis" + ( any ? ", assimetria_pares.txt" : "" ) + "\n" );
    b.append( "Os pares mais curtos que ~1 comprimento de onda não dão picks: isso é esperado." );
    return b.toString();
  }

  private void error( String s ) { JOptionPane.showMessageDialog( this, s, "SW Inversion", JOptionPane.WARNING_MESSAGE ); }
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
}
