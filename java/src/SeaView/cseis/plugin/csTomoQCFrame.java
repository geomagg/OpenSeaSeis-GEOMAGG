/* Tomography: QC of the Scholte phase-velocity picks of the node pairs
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BasicStroke;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GridLayout;
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.RenderingHints;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.event.WindowAdapter;
import java.awt.event.WindowEvent;
import java.awt.geom.Line2D;
import java.awt.geom.Path2D;
import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.JButton;
import javax.swing.JComboBox;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JSplitPane;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.ListSelectionModel;
import javax.swing.table.AbstractTableModel;

/**
 * Tomografia &gt; QC dos picks: the phase-velocity curves of all pairs (dispersao_pares.txt written by
 * {@link csTomoPick}) over the reference, c/c_ref versus distance and the map of the pairs at one frequency,
 * the table of the pairs; automatic filters and manual rejection of pairs and of single values.
 * Saves dispersao_pares_qc.txt (rejected values NaN, rejected pairs with status "descartado") and qc_estado.txt
 * (the rejections, read again when the folder is reopened).
 */
public final class csTomoQCFrame extends JFrame {
  private static csTomoQCFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  static final class P {
    String id, status;
    int lineA, rcvA, lineB, rcvB;
    double ax, ay, bx, by, dist, azim, snr;
    double[] v;
    boolean[] rej;
    boolean use = true;
    String label() { return "L" + lineA + "/" + rcvA + " – L" + lineB + "/" + rcvB; }
  }

  private File myDir;
  private double[] myF = new double[0], myRef = new double[0];
  private String[] myHead = new String[0];
  private final List<P> myPairs = new ArrayList<P>();
  private int myG = 0;              // frequency index shown in the scatter and the map
  private P mySel;
  private boolean myDirty;

  private final JTextField fDir = new JTextField( 40 );
  private final JComboBox<String> cFreq = new JComboBox<String>();
  private final JTextField fDev = new JTextField( "15", 4 ), fMad = new JTextField( "3", 4 ), fWl = new JTextField( "1.5", 4 ),
                           fSnr = new JTextField( "5", 4 ), fMinN = new JTextField( "3", 4 );
  private final JLabel lStat = new JLabel( " " );
  private final PairModel myModel = new PairModel();
  private final JTable myTable = new JTable( myModel );
  private final Curves myCurves = new Curves();
  private final Scatter myScatter = new Scatter();
  private final MapP myMap = new MapP();

  public static void showFrame( Component parent ) { showFrame( parent, null ); }
  /** Opens the window; dir (may be null) = folder of the subarray to load */
  public static void showFrame( Component parent, File dir ) {
    if( dir != null ) PREFS.put( "tomoDir", dir.getPath() );
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoQCFrame();
      ourFrame.setLocationRelativeTo( parent );
    }
    else if( dir != null && ( ourFrame.myDir == null || !ourFrame.myDir.equals( dir ) ) ) {
      ourFrame.fDir.setText( dir.getPath() );
      ourFrame.load();
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoQCFrame() {
    super( "SW Tomografia — QC dos picks dos pares" );
    setDefaultCloseOperation( DO_NOTHING_ON_CLOSE );
    addWindowListener( new WindowAdapter() {
      @Override public void windowClosing( WindowEvent e ) { if( confirm() ) dispose(); }
    } );
    JPanel r1 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bDir = new JButton( "Escolher..." ), bLoad = new JButton( "Ler" );
    r1.add( new JLabel( "Pasta do subarranjo:" ) ); r1.add( fDir ); r1.add( bDir ); r1.add( bLoad );
    r1.add( new JLabel( "   Frequência do mapa:" ) ); r1.add( cFreq );
    JPanel r2 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bAuto = new JButton( "Aplicar filtros" ), bReset = new JButton( "Restaurar tudo" ), bSave = new JButton( "Salvar QC" ), bHelp = new JButton( "Ajuda" );
    r2.add( new JLabel( "Filtros: desvio da ref. ≤" ) ); r2.add( fDev ); r2.add( new JLabel( "%  |  ≤" ) ); r2.add( fMad );
    r2.add( new JLabel( "MAD da mediana  |  r/λ ≥" ) ); r2.add( fWl ); r2.add( new JLabel( "|  SNR ≥" ) ); r2.add( fSnr );
    r2.add( new JLabel( "|  valores por par ≥" ) ); r2.add( fMinN );
    for( JButton b : new JButton[]{ bAuto, bReset, bSave, bHelp } ) r2.add( b );
    JPanel r3 = new JPanel( new FlowLayout( FlowLayout.LEFT ) );
    JButton bDrop = new JButton( "Descartar par" ), bUse = new JButton( "Usar par" );
    r3.add( bDrop ); r3.add( bUse );
    r3.add( new JLabel( "  Curvas: clique = seleciona o par | arrastar = descarta os valores no retângulo (Shift = restaura) | Ctrl+clique = liga/desliga o valor" ) );
    r3.add( lStat );
    fDev.setToolTipText( "Descarta valores com |c/c_ref − 1| maior que isto" );
    fMad.setToolTipText( "Descarta valores a mais que N desvios absolutos medianos (×1.4826) da mediana da frequência" );
    fWl.setToolTipText( "Descarta valores com distância do par < este valor × comprimento de onda (c/f)" );
    fSnr.setToolTipText( "Descarta os pares com SNR da correlação menor" );
    fMinN.setToolTipText( "Descarta os pares com menos valores que isto depois dos outros filtros" );
    JPanel top = new JPanel( new GridLayout( 3, 1 ) );
    top.add( r1 ); top.add( r2 ); top.add( r3 );

    myTable.setSelectionMode( ListSelectionModel.SINGLE_SELECTION );
    myTable.setAutoCreateRowSorter( true );
    myTable.getSelectionModel().addListSelectionListener( e -> {
      if( e.getValueIsAdjusting() ) return;
      int r = myTable.getSelectedRow();
      mySel = ( r >= 0 ) ? myPairs.get( myTable.convertRowIndexToModel( r ) ) : null;
      repaintAll();
    } );
    JPanel plots = new JPanel( new GridLayout( 1, 2, 4, 4 ) );
    JPanel right = new JPanel( new GridLayout( 2, 1, 4, 4 ) );
    right.add( myScatter ); right.add( myMap );
    plots.add( myCurves ); plots.add( right );
    JScrollPane sp = new JScrollPane( myTable );
    sp.setPreferredSize( new Dimension( 800, 200 ) );
    JSplitPane split = new JSplitPane( JSplitPane.VERTICAL_SPLIT, plots, sp );
    split.setResizeWeight( 0.72 );
    JPanel all = new JPanel( new BorderLayout( 4, 4 ) );
    all.add( top, BorderLayout.NORTH );
    all.add( split, BorderLayout.CENTER );
    setContentPane( all );

    bDir.addActionListener( e -> {
      JFileChooser fc = new JFileChooser( fDir.getText().isEmpty() ? null : new File( fDir.getText() ) );
      fc.setFileSelectionMode( JFileChooser.DIRECTORIES_ONLY );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) { fDir.setText( fc.getSelectedFile().getPath() ); load(); }
    } );
    bLoad.addActionListener( e -> load() );
    fDir.addActionListener( e -> load() );
    cFreq.addActionListener( e -> { myG = Math.max( 0, cFreq.getSelectedIndex() ); repaintAll(); } );
    bAuto.addActionListener( e -> autoFilter() );
    bReset.addActionListener( e -> { for( P p : myPairs ) { p.use = true; Arrays.fill( p.rej, false ); } changed(); } );
    bSave.addActionListener( e -> save() );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );
    bDrop.addActionListener( e -> { if( mySel != null ) { mySel.use = false; changed(); } } );
    bUse.addActionListener( e -> { if( mySel != null ) { mySel.use = true; changed(); } } );

    setSize( 1500, 1000 );
    String d = PREFS.get( "tomoDir", "" );
    if( !d.isEmpty() && new File( d, "dispersao_pares.txt" ).isFile() ) { fDir.setText( d ); load(); }
  }

  //------------------------------------------------------------------
  private void load() {
    if( !confirm() ) return;
    File dir = new File( fDir.getText().trim() ), f = new File( dir, "dispersao_pares.txt" );
    if( !f.isFile() ) { error( "Não encontrei " + f + "\nRode antes SW Tomografia > Pick automático da Scholte nos pares." ); return; }
    myPairs.clear();
    try( BufferedReader r = Files.newBufferedReader( f.toPath(), StandardCharsets.UTF_8 ) ) {
      String s;
      List<String> head = new ArrayList<String>();
      while( ( s = r.readLine() ) != null ) {
        if( s.startsWith( "#" ) ) { head.add( s ); continue; }
        String[] t = s.split( "\t" );
        if( t[0].equals( "par" ) ) {
          myF = new double[t.length - 13];
          for( int i = 13; i < t.length; i++ ) myF[i - 13] = Double.parseDouble( t[i] );
          continue;
        }
        double[] v = new double[myF.length];
        for( int i = 0; i < v.length; i++ ) v[i] = ( 13 + i < t.length ) ? parse( t[13 + i] ) : Double.NaN;
        if( t[0].equals( "ref" ) ) { myRef = v; continue; }
        P p = new P();
        p.id = t[0];
        p.lineA = Integer.parseInt( t[1] ); p.rcvA = Integer.parseInt( t[2] ); p.lineB = Integer.parseInt( t[3] ); p.rcvB = Integer.parseInt( t[4] );
        p.ax = parse( t[5] ); p.ay = parse( t[6] ); p.bx = parse( t[7] ); p.by = parse( t[8] );
        p.dist = parse( t[9] ); p.azim = parse( t[10] ); p.snr = parse( t[11] ); p.status = t[12];
        p.v = v; p.rej = new boolean[v.length];
        myPairs.add( p );
      }
      myHead = head.toArray( new String[0] );
    }
    catch( Exception e ) { error( "Erro lendo " + f + ":\n" + e.getMessage() ); return; }
    if( myRef.length != myF.length ) { error( "Arquivo sem a linha da referência: " + f ); return; }
    myDir = dir;
    PREFS.put( "tomoDir", dir.getPath() );
    // previous QC
    File st = new File( dir, "qc_estado.txt" );
    if( st.isFile() ) {
      Map<String,P> byId = new HashMap<String,P>();
      for( P p : myPairs ) byId.put( p.id, p );
      try( BufferedReader r = Files.newBufferedReader( st.toPath(), StandardCharsets.UTF_8 ) ) {
        String s;
        while( ( s = r.readLine() ) != null ) {
          if( s.startsWith( "#" ) || s.trim().isEmpty() ) continue;
          String[] t = s.split( "\t" );
          P p = byId.get( t[1] );
          if( p == null ) continue;
          if( t[0].equals( "par" ) ) p.use = false;
          else if( t[0].equals( "valor" ) && t.length > 2 ) {
            double fr = Double.parseDouble( t[2] );
            for( int g = 0; g < myF.length; g++ ) if( Math.abs( myF[g] - fr ) < 1e-4 ) p.rej[g] = true;
          }
        }
      }
      catch( Exception e ) { error( "Erro lendo " + st + ": " + e.getMessage() ); }
    }
    cFreq.removeAllItems();
    int best = 0, bestN = -1;
    for( int g = 0; g < myF.length; g++ ) {
      cFreq.addItem( String.format( Locale.US, "%.3f Hz", myF[g] ) );
      int n = 0;
      for( P p : myPairs ) if( !Double.isNaN( p.v[g] ) ) n++;
      if( n > bestN ) { bestN = n; best = g; }
    }
    cFreq.setSelectedIndex( best );
    mySel = null;
    myDirty = false;
    setTitle( "SW Tomografia — QC dos picks dos pares — " + dir.getName() );
    changed();
    myDirty = false;
    myCurves.fit();
    myMap.fit();
  }
  private static double parse( String s ) { try { return Double.parseDouble( s ); } catch( Exception e ) { return Double.NaN; } }

  boolean ok( P p, int g ) { return p.use && !p.rej[g] && !Double.isNaN( p.v[g] ); }
  int nOk( P p ) { int n = 0; for( int g = 0; g < myF.length; g++ ) if( ok( p, g ) ) n++; return n; }
  double dev( P p ) {
    double s = 0; int n = 0;
    for( int g = 0; g < myF.length; g++ ) if( !Double.isNaN( p.v[g] ) && !p.rej[g] ) { s += Math.abs( p.v[g] / myRef[g] - 1 ); n++; }
    return n > 0 ? 100 * s / n : Double.NaN;
  }
  double median( int g ) {
    List<Double> v = new ArrayList<Double>();
    for( P p : myPairs ) if( ok( p, g ) ) v.add( p.v[g] );
    if( v.isEmpty() ) return Double.NaN;
    java.util.Collections.sort( v );
    return v.get( v.size() / 2 );
  }

  private void autoFilter() {
    double dev, mad, wl, snr; int minN;
    try { dev = num( fDev ) / 100; mad = num( fMad ); wl = num( fWl ); snr = num( fSnr ); minN = (int)num( fMinN ); }
    catch( Exception e ) { error( e.getMessage() ); return; }
    int nv = 0, np = 0;
    for( P p : myPairs ) {
      if( p.snr < snr && p.use ) { p.use = false; np++; }
      for( int g = 0; g < myF.length; g++ ) {
        if( Double.isNaN( p.v[g] ) || p.rej[g] ) continue;
        if( ( dev > 0 && Math.abs( p.v[g] / myRef[g] - 1 ) > dev ) || ( wl > 0 && p.dist < wl * p.v[g] / myF[g] ) ) { p.rej[g] = true; nv++; }
      }
    }
    if( mad > 0 ) {
      for( int g = 0; g < myF.length; g++ ) {
        List<Double> v = new ArrayList<Double>();
        for( P p : myPairs ) if( ok( p, g ) ) v.add( p.v[g] );
        if( v.size() < 5 ) continue;
        java.util.Collections.sort( v );
        double med = v.get( v.size() / 2 );
        double[] ad = new double[v.size()];
        for( int i = 0; i < ad.length; i++ ) ad[i] = Math.abs( v.get( i ) - med );
        Arrays.sort( ad );
        double s = 1.4826 * ad[ad.length / 2];
        if( s <= 0 ) continue;
        for( P p : myPairs ) if( ok( p, g ) && Math.abs( p.v[g] - med ) > mad * s ) { p.rej[g] = true; nv++; }
      }
    }
    for( P p : myPairs ) if( p.use && nOk( p ) < minN && countValid( p ) > 0 ) { p.use = false; np++; }
    lStat.setText( String.format( "  filtros: %d valores e %d pares descartados", nv, np ) );
    changed();
  }
  private int countValid( P p ) { int n = 0; for( double x : p.v ) if( !Double.isNaN( x ) ) n++; return n; }

  private void changed() {
    myDirty = true;
    int nu = 0, nvals = 0, nwith = 0;
    for( P p : myPairs ) { if( countValid( p ) > 0 ) nwith++; if( p.use && nOk( p ) > 0 ) { nu++; nvals += nOk( p ); } }
    setTitle( "SW Tomografia — QC dos picks dos pares — " + ( myDir != null ? myDir.getName() : "" ) + String.format( "  (%d de %d pares com valores em uso, %d valores)", nu, nwith, nvals ) );
    myModel.fireTableDataChanged();
    repaintAll();
  }
  private void repaintAll() { myCurves.repaint(); myScatter.repaint(); myMap.repaint(); }

  private void select( P p ) {
    mySel = p;
    if( p != null ) {
      int i = myTable.convertRowIndexToView( myPairs.indexOf( p ) );
      if( i >= 0 ) { myTable.setRowSelectionInterval( i, i ); myTable.scrollRectToVisible( myTable.getCellRect( i, 0, true ) ); }
    }
    repaintAll();
  }

  private void save() {
    if( myDir == null ) return;
    try {
      try( PrintWriter w = new PrintWriter( new File( myDir, "dispersao_pares_qc.txt" ), "UTF-8" ) ) {
        for( String h : myHead ) w.println( h );
        w.println( String.format( Locale.US, "# QC: filtros desvio %s%%, MAD %s, r/lambda %s, SNR %s, valores por par %s; valores descartados = NaN, pares descartados: status descartado",
            fDev.getText(), fMad.getText(), fWl.getText(), fSnr.getText(), fMinN.getText() ) );
        StringBuilder hd = new StringBuilder( "par\tlinha_a\trcv_a\tlinha_b\trcv_b\tx_a\ty_a\tx_b\ty_b\tdist_m\tazim_graus\tsnr\tstatus" );
        for( double f : myF ) hd.append( String.format( Locale.US, "\t%.4f", f ) );
        w.println( hd );
        StringBuilder rr = new StringBuilder( "ref\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\treferencia" );
        for( double c : myRef ) rr.append( String.format( Locale.US, "\t%.1f", c ) );
        w.println( rr );
        for( P p : myPairs ) {
          String st = !p.use ? "descartado" : nOk( p ) == 0 ? ( p.status.equals( "ok" ) ? "sem_valores" : p.status ) : "ok";
          StringBuilder b = new StringBuilder( String.format( Locale.US, "%s\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.1f\t%.1f\t%.2f\t%s",
              p.id, p.lineA, p.rcvA, p.lineB, p.rcvB, p.ax, p.ay, p.bx, p.by, p.dist, p.azim, p.snr, st ) );
          for( int g = 0; g < myF.length; g++ ) b.append( ok( p, g ) ? String.format( Locale.US, "\t%.1f", p.v[g] ) : "\tNaN" );
          w.println( b );
        }
      }
      try( PrintWriter w = new PrintWriter( new File( myDir, "qc_estado.txt" ), "UTF-8" ) ) {
        w.println( "# QC dos picks: par<TAB>id = par descartado; valor<TAB>id<TAB>freq = valor descartado" );
        for( P p : myPairs ) {
          if( !p.use ) w.println( "par\t" + p.id );
          for( int g = 0; g < myF.length; g++ ) if( p.rej[g] ) w.println( String.format( Locale.US, "valor\t%s\t%.4f", p.id, myF[g] ) );
        }
      }
      myDirty = false;
      lStat.setText( "  salvo em " + new File( myDir, "dispersao_pares_qc.txt" ) );
    }
    catch( IOException e ) { error( "Erro ao salvar: " + e.getMessage() ); }
  }

  private boolean confirm() {
    if( !myDirty || myDir == null ) return true;
    int a = JOptionPane.showConfirmDialog( this, "Salvar o QC antes?", "SW Tomografia", JOptionPane.YES_NO_CANCEL_OPTION );
    if( a == JOptionPane.CANCEL_OPTION || a == JOptionPane.CLOSED_OPTION ) return false;
    if( a == JOptionPane.YES_OPTION ) save();
    return true;
  }
  private void error( String s ) { JOptionPane.showMessageDialog( this, s, "SW Tomografia", JOptionPane.WARNING_MESSAGE ); }
  private static double num( JTextField f ) {
    try { return Double.parseDouble( f.getText().trim().replace( ',', '.' ) ); }
    catch( NumberFormatException e ) { throw new NumberFormatException( "Valor inválido: " + f.getText() ); }
  }

  //------------------------------------------------------------------
  private final class PairModel extends AbstractTableModel {
    final String[] cols = { "Usar", "Par", "Node A – node B", "Dist. [km]", "Azim.", "SNR", "Valores", "Desvio médio [%]", "Status do pick" };
    public int getRowCount() { return myPairs.size(); }
    public int getColumnCount() { return cols.length; }
    @Override public String getColumnName( int c ) { return cols[c]; }
    @Override public Class<?> getColumnClass( int c ) {
      return c == 0 ? Boolean.class : ( c == 1 || c == 6 ) ? Integer.class : ( c == 2 || c == 8 ) ? String.class : Double.class;
    }
    @Override public boolean isCellEditable( int r, int c ) { return c == 0; }
    @Override public void setValueAt( Object v, int r, int c ) { if( c == 0 ) { myPairs.get( r ).use = (Boolean)v; changed(); } }
    public Object getValueAt( int r, int c ) {
      P p = myPairs.get( r );
      switch( c ) {
        case 0: return p.use;
        case 1: try { return Integer.parseInt( p.id ); } catch( Exception e ) { return 0; }
        case 2: return p.label();
        case 3: return Math.round( p.dist / 10.0 ) / 100.0;
        case 4: return Math.round( p.azim * 10 ) / 10.0;
        case 5: return Math.round( p.snr * 10 ) / 10.0;
        case 6: return nOk( p );
        case 7: { double d = dev( p ); return Double.isNaN( d ) ? null : Math.round( d * 10 ) / 10.0; }
        default: return p.status;
      }
    }
  }

  //------------------------------------------------------------------
  /** Plot area with linear axes */
  private abstract class Plot extends JPanel {
    double x0 = 0, x1 = 1, y0 = 0, y1 = 1;
    final int L = 70, R = 15, T = 28, B = 45;
    String xl = "", yl = "", title = "";
    Plot() { setBackground( Color.white ); setPreferredSize( new Dimension( 500, 350 ) ); }
    int px( double x ) { return L + (int)Math.round( ( x - x0 ) / ( x1 - x0 ) * ( getWidth() - L - R ) ); }
    int py( double y ) { return getHeight() - B - (int)Math.round( ( y - y0 ) / ( y1 - y0 ) * ( getHeight() - T - B ) ); }
    double wx( int p ) { return x0 + ( p - L ) * ( x1 - x0 ) / ( getWidth() - L - R ); }
    double wy( int p ) { return y0 + ( getHeight() - B - p ) * ( y1 - y0 ) / ( getHeight() - T - B ); }
    void axes( Graphics2D g ) {
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      g.setColor( Color.black );
      g.drawRect( L, T, getWidth() - L - R, getHeight() - T - B );
      Font f = g.getFont();
      g.setFont( f.deriveFont( Font.BOLD ) );
      g.drawString( title, L, T - 8 );
      g.setFont( f );
      double[] tx = ticks( x0, x1 ), ty = ticks( y0, y1 );
      for( double t : tx ) { int x = px( t ); if( x < L || x > getWidth() - R ) continue; g.setColor( new Color( 230, 230, 230 ) ); g.drawLine( x, T + 1, x, getHeight() - B - 1 ); g.setColor( Color.black ); g.drawLine( x, getHeight() - B, x, getHeight() - B + 4 ); String s = fmt( t ); g.drawString( s, x - g.getFontMetrics().stringWidth( s ) / 2, getHeight() - B + 17 ); }
      for( double t : ty ) { int y = py( t ); if( y < T || y > getHeight() - B ) continue; g.setColor( new Color( 230, 230, 230 ) ); g.drawLine( L + 1, y, getWidth() - R - 1, y ); g.setColor( Color.black ); g.drawLine( L - 4, y, L, y ); String s = fmt( t ); g.drawString( s, L - 6 - g.getFontMetrics().stringWidth( s ), y + 5 ); }
      g.drawString( xl, L + ( getWidth() - L - R ) / 2 - g.getFontMetrics().stringWidth( xl ) / 2, getHeight() - 8 );
      Graphics2D g2 = (Graphics2D)g.create();
      g2.rotate( -Math.PI / 2 );
      g2.drawString( yl, -( T + ( getHeight() - T - B ) / 2 ) - g.getFontMetrics().stringWidth( yl ) / 2, 16 );
      g2.dispose();
      g.clipRect( L + 1, T + 1, getWidth() - L - R - 1, getHeight() - T - B - 1 );
    }
  }
  static double[] ticks( double a, double b ) {
    double span = Math.abs( b - a );
    if( span <= 0 ) return new double[0];
    double st = Math.pow( 10, Math.floor( Math.log10( span / 5 ) ) );
    for( double m : new double[]{ 1, 2, 5, 10 } ) if( span / ( st * m ) <= 7 ) { st *= m; break; }
    List<Double> t = new ArrayList<Double>();
    for( double v = Math.ceil( Math.min( a, b ) / st ) * st; v <= Math.max( a, b ) + 1e-9 * st; v += st ) t.add( v );
    double[] o = new double[t.size()];
    for( int i = 0; i < o.length; i++ ) o[i] = t.get( i );
    return o;
  }
  static String fmt( double v ) {
    if( Math.abs( v - Math.rint( v ) ) < 1e-9 ) return String.valueOf( (long)Math.rint( v ) );
    return new java.math.BigDecimal( v ).round( new java.math.MathContext( 4 ) ).stripTrailingZeros().toPlainString();
  }

  /** c(f) of all pairs */
  private final class Curves extends Plot {
    Point drag0, drag1;
    Curves() {
      title = "Velocidade de fase dos pares (cinza), referência (vermelho), mediana (preto)";
      xl = "frequência [Hz]"; yl = "velocidade de fase [m/s]";
      MouseAdapter m = new MouseAdapter() {
        @Override public void mousePressed( MouseEvent e ) { drag0 = e.getPoint(); drag1 = null; }
        @Override public void mouseDragged( MouseEvent e ) { drag1 = e.getPoint(); repaint(); }
        @Override public void mouseReleased( MouseEvent e ) {
          if( drag1 != null && drag0.distance( drag1 ) > 5 ) {
            Rectangle r = new Rectangle( Math.min( drag0.x, drag1.x ), Math.min( drag0.y, drag1.y ), Math.abs( drag0.x - drag1.x ), Math.abs( drag0.y - drag1.y ) );
            boolean restore = e.isShiftDown();
            int n = 0;
            for( P p : myPairs ) for( int g = 0; g < myF.length; g++ )
              if( !Double.isNaN( p.v[g] ) && ( restore || p.use ) && r.contains( px( myF[g] ), py( p.v[g] ) ) && p.rej[g] != !restore ) { p.rej[g] = !restore; n++; }
            lStat.setText( "  " + n + ( restore ? " valores restaurados" : " valores descartados" ) );
            drag0 = drag1 = null;
            changed();
            return;
          }
          drag0 = drag1 = null;
          // nearest value
          P best = null; int bg = -1; double bd = 12;
          for( P p : myPairs ) for( int g = 0; g < myF.length; g++ ) {
            if( Double.isNaN( p.v[g] ) || !p.use ) continue;
            double d = e.getPoint().distance( px( myF[g] ), py( p.v[g] ) );
            if( d < bd ) { bd = d; best = p; bg = g; }
          }
          if( best != null && e.isControlDown() ) { best.rej[bg] = !best.rej[bg]; changed(); }
          select( best );
        }
      };
      addMouseListener( m );
      addMouseMotionListener( m );
    }
    void fit() {
      if( myF.length == 0 ) return;
      double lo = Double.MAX_VALUE, hi = 0;
      for( double c : myRef ) { lo = Math.min( lo, c ); hi = Math.max( hi, c ); }
      for( P p : myPairs ) for( double c : p.v ) if( !Double.isNaN( c ) ) { lo = Math.min( lo, c ); hi = Math.max( hi, c ); }
      double df = myF.length > 1 ? myF[1] - myF[0] : 0.01;
      x0 = myF[0] - df / 2; x1 = myF[myF.length - 1] + df / 2;
      y0 = Math.max( 0, lo - 0.05 * ( hi - lo ) ); y1 = hi + 0.05 * ( hi - lo );
      repaint();
    }
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      axes( g );
      if( myF.length == 0 ) return;
      g.setColor( new Color( 0, 120, 0, 60 ) );
      g.fillRect( px( myF[myG] ) - 2, T, 5, getHeight() - T - B );
      g.setStroke( new BasicStroke( 1f ) );
      for( P p : myPairs ) {
        if( !p.use ) continue;
        g.setColor( new Color( 90, 90, 90, 70 ) );
        Path2D path = null;
        for( int gg = 0; gg < myF.length; gg++ ) {
          if( !ok( p, gg ) ) { path = draw( g, path ); continue; }
          if( path == null ) { path = new Path2D.Double(); path.moveTo( px( myF[gg] ), py( p.v[gg] ) ); }
          else path.lineTo( px( myF[gg] ), py( p.v[gg] ) );
        }
        draw( g, path );
      }
      g.setColor( new Color( 220, 0, 0, 150 ) );
      for( P p : myPairs ) for( int gg = 0; gg < myF.length; gg++ ) if( p.use && p.rej[gg] && !Double.isNaN( p.v[gg] ) ) {
        int x = px( myF[gg] ), y = py( p.v[gg] );
        g.drawLine( x - 3, y - 3, x + 3, y + 3 ); g.drawLine( x - 3, y + 3, x + 3, y - 3 );
      }
      g.setStroke( new BasicStroke( 3f ) );
      g.setColor( Color.red );
      for( int gg = 1; gg < myF.length; gg++ ) g.draw( new Line2D.Double( px( myF[gg-1] ), py( myRef[gg-1] ), px( myF[gg] ), py( myRef[gg] ) ) );
      g.setColor( Color.black );
      g.setStroke( new BasicStroke( 2f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 1f, new float[]{ 8f, 5f }, 0f ) );
      double prev = Double.NaN;
      for( int gg = 0; gg < myF.length; gg++ ) {
        double m = median( gg );
        if( gg > 0 && !Double.isNaN( m ) && !Double.isNaN( prev ) ) g.draw( new Line2D.Double( px( myF[gg-1] ), py( prev ), px( myF[gg] ), py( m ) ) );
        prev = m;
      }
      if( mySel != null ) {
        g.setStroke( new BasicStroke( 3f ) );
        g.setColor( new Color( 0, 70, 255 ) );
        for( int gg = 0; gg < myF.length; gg++ ) if( !Double.isNaN( mySel.v[gg] ) ) {
          int x = px( myF[gg] ), y = py( mySel.v[gg] );
          if( mySel.rej[gg] || !mySel.use ) g.drawRect( x - 3, y - 3, 6, 6 ); else g.fillOval( x - 4, y - 4, 8, 8 );
          if( gg > 0 && !Double.isNaN( mySel.v[gg-1] ) ) g.drawLine( px( myF[gg-1] ), py( mySel.v[gg-1] ), x, y );
        }
        g.drawString( "par " + mySel.id + ": " + mySel.label() + String.format( Locale.US, ", %.2f km", mySel.dist / 1000 ), L + 8, T + 18 );
      }
      if( drag0 != null && drag1 != null ) {
        g.setStroke( new BasicStroke( 1f ) );
        g.setColor( Color.magenta );
        g.drawRect( Math.min( drag0.x, drag1.x ), Math.min( drag0.y, drag1.y ), Math.abs( drag0.x - drag1.x ), Math.abs( drag0.y - drag1.y ) );
      }
    }
    private Path2D draw( Graphics2D g, Path2D p ) { if( p != null ) g.draw( p ); return null; }
  }

  /** c / c_ref versus distance at the chosen frequency */
  private final class Scatter extends Plot {
    Scatter() {
      xl = "distância do par [km]"; yl = "c / c_ref";
      addMouseListener( new MouseAdapter() {
        @Override public void mouseClicked( MouseEvent e ) {
          P best = null; double bd = 10;
          for( P p : myPairs ) {
            if( Double.isNaN( p.v[myG] ) ) continue;
            double d = e.getPoint().distance( px( p.dist / 1000 ), py( p.v[myG] / myRef[myG] ) );
            if( d < bd ) { bd = d; best = p; }
          }
          if( best != null && e.isControlDown() ) { best.rej[myG] = !best.rej[myG]; changed(); }
          select( best );
        }
      } );
    }
    @Override protected void paintComponent( Graphics g0 ) {
      Graphics2D g = (Graphics2D)g0;
      if( myF.length == 0 ) { super.paintComponent( g0 ); return; }
      title = String.format( Locale.US, "c / c_ref × distância em %.3f Hz (λ_ref = %.1f km)", myF[myG], myRef[myG] / myF[myG] / 1000 );
      double dm = 1;
      for( P p : myPairs ) dm = Math.max( dm, p.dist / 1000 );
      x0 = 0; x1 = dm * 1.05; y0 = 0.7; y1 = 1.3;
      for( P p : myPairs ) if( !Double.isNaN( p.v[myG] ) ) { double q = p.v[myG] / myRef[myG]; y0 = Math.min( y0, q - 0.02 ); y1 = Math.max( y1, q + 0.02 ); }
      super.paintComponent( g0 );
      axes( g );
      g.setColor( Color.red );
      g.drawLine( L, py( 1 ), getWidth() - R, py( 1 ) );
      double lam = myRef[myG] / myF[myG] / 1000;
      g.setColor( new Color( 0, 120, 0 ) );
      for( int k = 1; k <= 3; k++ ) { int x = px( k * lam ); g.drawLine( x, T, x, getHeight() - B ); g.drawString( k + "λ", x + 3, T + 14 ); }
      for( P p : myPairs ) {
        if( Double.isNaN( p.v[myG] ) ) continue;
        int x = px( p.dist / 1000 ), y = py( p.v[myG] / myRef[myG] );
        if( ok( p, myG ) ) { g.setColor( Color.darkGray ); g.fillOval( x - 3, y - 3, 6, 6 ); }
        else { g.setColor( Color.red ); g.drawLine( x - 3, y - 3, x + 3, y + 3 ); g.drawLine( x - 3, y + 3, x + 3, y - 3 ); }
      }
      if( mySel != null && !Double.isNaN( mySel.v[myG] ) ) {
        g.setColor( new Color( 0, 70, 255 ) );
        int x = px( mySel.dist / 1000 ), y = py( mySel.v[myG] / myRef[myG] );
        g.setStroke( new BasicStroke( 2f ) );
        g.drawOval( x - 6, y - 6, 12, 12 );
      }
    }
  }

  /** Map of the pairs coloured by c / c_ref at the chosen frequency */
  private final class MapP extends JPanel {
    double cx, cy, scale = 1;
    boolean fitted;
    MapP() {
      setBackground( Color.white );
      addComponentListener( new java.awt.event.ComponentAdapter() {
        @Override public void componentResized( java.awt.event.ComponentEvent e ) { fitted = false; repaint(); }
      } );
      addMouseListener( new MouseAdapter() {
        @Override public void mouseClicked( MouseEvent e ) {
          P best = null; double bd = 8;
          for( P p : myPairs ) {
            if( Double.isNaN( p.v[myG] ) ) continue;
            double d = Line2D.ptSegDist( sx( p.ax ), sy( p.ay ), sx( p.bx ), sy( p.by ), e.getX(), e.getY() );
            if( d < bd ) { bd = d; best = p; }
          }
          select( best );
        }
      } );
    }
    void fit() {
      double xa = Double.MAX_VALUE, xb = -Double.MAX_VALUE, ya = Double.MAX_VALUE, yb = -Double.MAX_VALUE;
      for( P p : myPairs ) { xa = Math.min( xa, Math.min( p.ax, p.bx ) ); xb = Math.max( xb, Math.max( p.ax, p.bx ) ); ya = Math.min( ya, Math.min( p.ay, p.by ) ); yb = Math.max( yb, Math.max( p.ay, p.by ) ); }
      if( xa > xb || getWidth() < 50 || getHeight() < 50 ) { fitted = false; return; }
      fitted = true;
      cx = ( xa + xb ) / 2; cy = ( ya + yb ) / 2;
      double w = Math.max( 1, getWidth() - 40 ), h = Math.max( 1, getHeight() - 70 );
      scale = Math.min( w / Math.max( 1, xb - xa ), h / Math.max( 1, yb - ya ) );
      repaint();
    }
    double sx( double x ) { return getWidth() / 2.0 + ( x - cx ) * scale; }
    double sy( double y ) { return ( getHeight() + 25 ) / 2.0 - ( y - cy ) * scale; }
    Color col( double q ) {   // q = c/cref - 1, +-15% full scale: slow red, fast blue, 0 light gray
      double t = Math.max( -1, Math.min( 1, q / 0.15 ) ), a = Math.abs( t );
      int[] e = ( t < 0 ) ? new int[]{ 215, 25, 28 } : new int[]{ 30, 90, 220 };
      return new Color( (int)( 225 + a * ( e[0] - 225 ) ), (int)( 225 + a * ( e[1] - 225 ) ), (int)( 225 + a * ( e[2] - 225 ) ) );
    }
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      if( myF.length == 0 ) return;
      if( !fitted && !myPairs.isEmpty() ) fit();
      g.setColor( Color.black );
      g.setFont( g.getFont().deriveFont( Font.BOLD ) );
      g.drawString( String.format( Locale.US, "Pares em %.3f Hz: c/c_ref − 1 (vermelho = lento, azul = rápido, ±15%%)", myF[myG] ), 8, 18 );
      List<P> sorted = new ArrayList<P>( myPairs );
      sorted.sort( ( a, b ) -> Double.compare( b.dist, a.dist ) );   // short pairs on top
      g.setStroke( new BasicStroke( 2f ) );
      for( P p : sorted ) {
        if( !ok( p, myG ) ) continue;
        Color c = col( p.v[myG] / myRef[myG] - 1 );
        g.setColor( new Color( c.getRed(), c.getGreen(), c.getBlue(), 160 ) );
        g.draw( new Line2D.Double( sx( p.ax ), sy( p.ay ), sx( p.bx ), sy( p.by ) ) );
      }
      g.setColor( Color.black );
      for( P p : myPairs ) { g.fillOval( (int)sx( p.ax ) - 2, (int)sy( p.ay ) - 2, 4, 4 ); g.fillOval( (int)sx( p.bx ) - 2, (int)sy( p.by ) - 2, 4, 4 ); }
      if( mySel != null ) {
        g.setStroke( new BasicStroke( 4f ) );
        g.setColor( new Color( 0, 70, 255 ) );
        g.draw( new Line2D.Double( sx( mySel.ax ), sy( mySel.ay ), sx( mySel.bx ), sy( mySel.by ) ) );
      }
      // colour bar
      int x0 = getWidth() - 170, y0 = getHeight() - 22;
      for( int i = 0; i < 120; i++ ) { g.setColor( col( ( i / 119.0 * 2 - 1 ) * 0.15 ) ); g.fillRect( x0 + i, y0, 1, 10 ); }
      g.setColor( Color.black );
      g.setFont( g.getFont().deriveFont( Font.PLAIN ) );
      g.drawString( "−15%", x0 - 36, y0 + 10 ); g.drawString( "+15%", x0 + 124, y0 + 10 );
    }
  }
}
