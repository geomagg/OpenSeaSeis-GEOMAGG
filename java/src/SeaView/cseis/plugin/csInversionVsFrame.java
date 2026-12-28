/* Window of the Vs inversion of the f-c picks
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BasicStroke;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.FontMetrics;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GridLayout;
import java.awt.RenderingHints;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.function.Consumer;
import java.util.function.Supplier;
import javax.swing.BorderFactory;
import javax.swing.BoxLayout;
import javax.swing.JButton;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JSplitPane;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;
import javax.swing.filechooser.FileNameExtensionFilter;
import javax.swing.table.DefaultTableModel;

/**
 * Inversion of the picks of the f-c window for Vs (Vp and density fixed): water column, layer table
 * (thickness, Vp, density, initial Vs; the result in the last column), picks with the initial and the
 * computed curves, and the Vs profile. The computation runs in the background; the computed curve is
 * also handed back to the f-c window (curveSink).
 */
public final class csInversionVsFrame extends JFrame {
  private static final String[] COLS = { "Camada", "Topo [m]", "Espessura [m]", "Vp [m/s]", "ρ [kg/m³]", "Vs inicial [m/s]", "Vs invertido [m/s]" };
  private final Supplier<List<double[]>> myPickSource;
  private final Consumer<double[][]> myCurveSink;
  private final String myTitle;
  private double[] myF = new double[0], myC = new double[0];
  private final JTextField myHw = new JTextField( "2000", 6 ), myAw = new JTextField( "1500", 5 ), myRw = new JTextField( "1030", 5 );
  private final JTextField myN = new JTextField( "12", 3 ), myZmax = new JTextField( 6 ), myVp = new JTextField( "1700", 5 ), myVpHs = new JTextField( 5 ), myRho = new JTextField( "1800", 5 );
  private final JTextField myIters = new JTextField( "15", 3 ), myAlpha = new JTextField( "0.1", 4 ), myVsMin = new JTextField( "30", 5 ), myVsMax = new JTextField( "4000", 5 );
  private final DefaultTableModel myTable = new DefaultTableModel( COLS, 0 ) {
    @Override public boolean isCellEditable( int r, int c ) {
      if( c == 2 ) return r < getRowCount() - 1;
      return c >= 3 && c <= 5;
    }
  };
  private final JLabel myStatus = new JLabel( " " ), myPickInfo = new JLabel( " " );
  private final JButton myRun = new JButton( "Inverter" ), myStop = new JButton( "Parar" );
  private final CurvePlot myCurvePlot = new CurvePlot();
  private final ProfilePlot myProfilePlot = new ProfilePlot();
  private csScholte.Model myStart;               // model of the table when the inversion started
  private csInversionVs.Result myResult;
  private double[] myCStart;                      // curve of the initial model
  private AtomicBoolean myStopFlag;

  public csInversionVsFrame( String title, Supplier<List<double[]>> pickSource, Consumer<double[][]> curveSink ) {
    super( "Inversão de Vs — " + title );
    myTitle = title;
    myPickSource = pickSource;
    myCurveSink = curveSink;
    setDefaultCloseOperation( DISPOSE_ON_CLOSE );

    JPanel rW = row();
    rW.add( new JLabel( "Lâmina d'água [m]" ) ); rW.add( myHw );
    rW.add( new JLabel( "Vp água [m/s]" ) ); rW.add( myAw );
    rW.add( new JLabel( "ρ água [kg/m³]" ) ); rW.add( myRw );
    JButton bPicks = new JButton( "Atualizar picks" );
    rW.add( bPicks ); rW.add( myPickInfo );
    myHw.setToolTipText( "Espessura da coluna d'água sobre o fundo (0 = sem água, onda Rayleigh)" );

    JPanel rM = row();
    rM.add( new JLabel( "Modelo inicial:  camadas" ) ); rM.add( myN );
    rM.add( new JLabel( "prof. máx abaixo do fundo [m]" ) ); rM.add( myZmax );
    rM.add( new JLabel( "Vp [m/s]" ) ); rM.add( myVp );
    rM.add( new JLabel( "Vp na base" ) ); rM.add( myVpHs );
    rM.add( new JLabel( "ρ [kg/m³]" ) ); rM.add( myRho );
    JButton bGen = new JButton( "Gerar modelo inicial" );
    rM.add( bGen );
    myZmax.setToolTipText( "Topo do semi-espaço. Padrão: λmáx/3 dos picks (abaixo disso os picks quase não enxergam)" );
    myVp.setToolTipText( "Vp e densidade ficam FIXOS na inversão; aqui vale o mesmo valor para todas as camadas. Edite a tabela para valores por camada" );
    myRho.setToolTipText( myVp.getToolTipText() );
    myVpHs.setToolTipText( "Vp no topo do semi-espaço: o Vp cresce linearmente do valor do campo Vp (fundo do mar) até este (fixo na inversão). Vazio = automático: igual ao Vp, ou 1,5 × o pick mais rápido se o Vp não permitir o Vs necessário" );
    bGen.setToolTipText( "Camadas mais finas no topo (a 1ª ~ λmín/4), crescendo com a profundidade; Vs inicial ≈ c/0,9 na profundidade λ/2,5" );

    JPanel rI = row();
    rI.add( new JLabel( "Iterações" ) ); rI.add( myIters );
    rI.add( new JLabel( "Suavização" ) ); rI.add( myAlpha );
    rI.add( new JLabel( "Vs mín" ) ); rI.add( myVsMin );
    rI.add( new JLabel( "Vs máx [m/s]" ) ); rI.add( myVsMax );
    JButton bCsv = new JButton( "Salvar CSV..." ), bHelp = new JButton( "Ajuda" );
    rI.add( myRun ); rI.add( myStop ); rI.add( bCsv ); rI.add( bHelp );
    myStop.setEnabled( false );
    myAlpha.setToolTipText( "Peso da suavidade entre camadas vizinhas (em ln Vs). 0 = sem suavização; maior = perfil mais liso, ajuste pior" );

    JTable table = new JTable( myTable );
    table.setFillsViewportHeight( true );
    table.putClientProperty( "terminateEditOnFocusLost", Boolean.TRUE );
    JScrollPane sp = new JScrollPane( table );
    sp.setPreferredSize( new Dimension( 900, table.getRowHeight() * 10 ) );

    JPanel top = new JPanel();
    top.setLayout( new BoxLayout( top, BoxLayout.Y_AXIS ) );
    for( javax.swing.JComponent c : new javax.swing.JComponent[]{ rW, rM, rI, myStatus } ) { c.setAlignmentX( 0f ); top.add( c ); }
    myStatus.setBorder( BorderFactory.createEmptyBorder( 2, 8, 2, 8 ) );
    JPanel plots = new JPanel( new GridLayout( 1, 2, 6, 0 ) );
    plots.add( myCurvePlot ); plots.add( myProfilePlot );
    plots.setPreferredSize( new Dimension( 900, 420 ) );
    JSplitPane split = new JSplitPane( JSplitPane.VERTICAL_SPLIT, sp, plots );
    split.setResizeWeight( 0.3 );
    getContentPane().setLayout( new BorderLayout() );
    getContentPane().add( top, BorderLayout.NORTH );
    getContentPane().add( split, BorderLayout.CENTER );

    bPicks.addActionListener( e -> { readPicks(); myCurvePlot.repaint(); } );
    bGen.addActionListener( e -> generate() );
    myRun.addActionListener( e -> run() );
    myStop.addActionListener( e -> { if( myStopFlag != null ) myStopFlag.set( true ); } );
    bCsv.addActionListener( e -> saveCsv() );
    bHelp.addActionListener( e -> csClockHelp.showDispersao( this ) );
    myTable.addTableModelListener( e -> { if( e.getColumn() != 1 && e.getColumn() != 6 ) SwingUtilities.invokeLater( this::refreshTops ); } );

    readPicks();
    if( myF.length > 0 ) generate();
    pack();
  }
  private static JPanel row() { return new JPanel( new FlowLayout( FlowLayout.LEFT, 6, 1 ) ); }

  /** Picks of the f-c window, sorted by frequency */
  private void readPicks() {
    List<double[]> l = new ArrayList<double[]>( myPickSource.get() );
    l.sort( ( a, b ) -> Double.compare( a[0], b[0] ) );
    myF = new double[l.size()]; myC = new double[l.size()];
    double lmax = 0;
    for( int i = 0; i < l.size(); i++ ) { myF[i] = l.get( i )[0]; myC[i] = l.get( i )[1]; lmax = Math.max( lmax, myC[i] / myF[i] ); }
    myPickInfo.setText( String.format( Locale.US, "%d picks", myF.length ) );
    if( myZmax.getText().trim().isEmpty() && lmax > 0 ) myZmax.setText( String.valueOf( Math.round( lmax / 3 ) ) );
  }

  private double num( JTextField t, String name ) {
    try { return Double.parseDouble( t.getText().trim().replace( ',', '.' ) ); }
    catch( NumberFormatException e ) { throw new IllegalArgumentException( "Valor inválido em \"" + name + "\": " + t.getText() ); }
  }

  private void generate() {
    try {
      if( myF.length < 3 ) throw new IllegalArgumentException( "Faça pelo menos 3 picks na janela f-c (clique esquerdo) e clique em \"Atualizar picks\"." );
      int n = (int)num( myN, "camadas" );
      if( n < 1 || n > 60 ) throw new IllegalArgumentException( "Camadas: de 1 a 60" );
      double zmax = num( myZmax, "prof. máx" ), vp = num( myVp, "Vp" ), rho = num( myRho, "ρ" );
      if( zmax <= 0 || vp <= 0 || rho <= 0 ) throw new IllegalArgumentException( "Prof. máx, Vp e ρ devem ser > 0" );
      csScholte.Model m = csInversionVs.initialModel( myF, myC, n, zmax, vp, rho, num( myHw, "lâmina" ), num( myAw, "Vp água" ), num( myRw, "ρ água" ) );
      double cMaxPick = 0;
      for( double c : myC ) cMaxPick = Math.max( cMaxPick, c );
      // the half-space must be faster than the fastest pick, and Vs < Vp/1.2
      double vpNeed = Math.ceil( 1.5 * cMaxPick / 100 ) * 100;
      boolean auto = myVpHs.getText().trim().isEmpty();
      double vpHs = auto ? ( vp / 1.2 > cMaxPick * 1.1 ? vp : vpNeed ) : num( myVpHs, "Vp na base" );
      if( vpHs <= 0 ) throw new IllegalArgumentException( "Vp na base deve ser > 0" );
      // Vp linear with depth, from vp at the sea floor to vpHs at the top of the half-space; Vs initial kept below Vp/1.2
      double z = 0;
      for( int i = 0; i < n; i++ ) {
        double zm = z + 0.5 * m.h[i];
        m.a[i] = vp + ( vpHs - vp ) * zm / zmax;
        m.b[i] = Math.min( m.b[i], m.a[i] / 1.2 );
        z += m.h[i];
      }
      m.a[n] = vpHs;
      m.b[n] = Math.min( Math.max( cMaxPick / 0.88, m.b[n - 1] ) * 1.05, vpHs / 1.2 );
      fillTable( m, null );
      myResult = null; myCStart = null; myStart = null;
      myCurveSink.accept( null );
      if( cMaxPick >= vpHs / 1.2 * 0.98 )
        myStatus.setText( String.format( Locale.US, "<html><font color='#c00000'>Atenção: com Vp = %.0f m/s na base o Vs fica limitado a %.0f m/s, mas o pick mais rápido tem c = %.0f m/s. " +
            "Use Vp na base ≥ %.0f m/s (ou deixe o campo vazio).</font></html>", vpHs, vpHs / 1.2, cMaxPick, vpNeed ) );
      else
        myStatus.setText( auto && vpHs != vp
            ? String.format( Locale.US, "Modelo inicial gerado. Vp de %3$.0f no fundo do mar a %1$.0f m/s na base (automático: o pick mais rápido, %2$.0f m/s, exige Vs maior que Vp/1,2). Ajuste a tabela se quiser e clique em Inverter.", vpHs, cMaxPick, vp )
            : "Modelo inicial gerado. Ajuste a tabela se quiser e clique em Inverter." );
      myCurvePlot.repaint(); myProfilePlot.repaint();
    }
    catch( IllegalArgumentException ex ) { JOptionPane.showMessageDialog( this, ex.getMessage(), "Inversão de Vs", JOptionPane.WARNING_MESSAGE ); }
  }

  private void fillTable( csScholte.Model m, csScholte.Model inv ) {
    myTable.setRowCount( 0 );
    int n = m.n();
    double z = 0;
    for( int i = 0; i <= n; i++ ) {
      myTable.addRow( new Object[]{ i < n ? String.valueOf( i + 1 ) : "semi-espaço", r0( z ), i < n ? r0( m.h[i] ) : "∞",
                                    r0( m.a[i] ), r0( m.r[i] ), r0( m.b[i] ), inv == null ? "" : r0( inv.b[i] ) } );
      if( i < n ) z += m.h[i];
    }
  }
  private static String r0( double v ) { return String.valueOf( Math.round( v ) ); }
  private void refreshTops() {
    double z = 0;
    for( int i = 0; i < myTable.getRowCount(); i++ ) {
      String t = r0( z );
      if( !t.equals( myTable.getValueAt( i, 1 ) ) ) myTable.setValueAt( t, i, 1 );
      if( i < myTable.getRowCount() - 1 ) {
        try { z += Double.parseDouble( String.valueOf( myTable.getValueAt( i, 2 ) ).replace( ',', '.' ) ); } catch( NumberFormatException e ) { return; }
      }
    }
    myProfilePlot.repaint();
  }

  /** Model of the table (initial Vs) */
  private csScholte.Model tableModel() {
    int rows = myTable.getRowCount();
    if( rows < 2 ) throw new IllegalArgumentException( "A tabela precisa de pelo menos 1 camada e o semi-espaço. Clique em \"Gerar modelo inicial\"." );
    csScholte.Model m = new csScholte.Model();
    m.hw = num( myHw, "lâmina" ); m.aw = num( myAw, "Vp água" ); m.rw = num( myRw, "ρ água" );
    if( m.hw < 0 || m.aw <= 0 || m.rw <= 0 ) throw new IllegalArgumentException( "Água: lâmina ≥ 0, Vp e ρ > 0" );
    int n = rows - 1;
    m.h = new double[n]; m.a = new double[n + 1]; m.b = new double[n + 1]; m.r = new double[n + 1];
    for( int i = 0; i <= n; i++ ) {
      try {
        if( i < n ) m.h[i] = cell( i, 2 );
        m.a[i] = cell( i, 3 ); m.r[i] = cell( i, 4 ); m.b[i] = cell( i, 5 );
      }
      catch( NumberFormatException e ) { throw new IllegalArgumentException( "Número inválido na linha " + ( i + 1 ) + " da tabela" ); }
      if( ( i < n && m.h[i] <= 0 ) || m.a[i] <= 0 || m.r[i] <= 0 || m.b[i] <= 0 ) throw new IllegalArgumentException( "Linha " + ( i + 1 ) + " da tabela: valores devem ser > 0" );
      if( m.b[i] >= m.a[i] / 1.2 ) m.b[i] = m.a[i] / 1.2 * 0.999;
    }
    return m;
  }
  private double cell( int r, int c ) { return Double.parseDouble( String.valueOf( myTable.getValueAt( r, c ) ).trim().replace( ',', '.' ) ); }

  private void run() {
    final csScholte.Model m;
    final csInversionVs.Settings s = new csInversionVs.Settings();
    try {
      if( myF.length < 3 ) throw new IllegalArgumentException( "Faça pelo menos 3 picks na janela f-c e clique em \"Atualizar picks\"." );
      m = tableModel();
      s.iters = (int)num( myIters, "iterações" ); s.alpha = num( myAlpha, "suavização" );
      s.vsMin = num( myVsMin, "Vs mín" ); s.vsMax = num( myVsMax, "Vs máx" );
      if( s.iters < 1 || s.alpha < 0 || s.vsMin <= 0 || s.vsMax <= s.vsMin ) throw new IllegalArgumentException( "Iterações ≥ 1, suavização ≥ 0, 0 < Vs mín < Vs máx" );
      // a trapped mode is slower than the half-space Vs, and Vs stays below Vp/1.2 and Vs max
      double cMaxPick = 0;
      for( double c : myC ) cMaxPick = Math.max( cMaxPick, c );
      int nh = m.b.length - 1;
      double vsTop = Math.min( s.vsMax, m.a[nh] / 1.2 );
      if( cMaxPick >= vsTop ) throw new IllegalArgumentException( String.format( Locale.US,
          "O pick mais rápido tem c = %.0f m/s: o semi-espaço precisa de Vs maior que isso,\n" +
          "mas o Vs dele está limitado a %.0f m/s (%s).\n\n" +
          "Aumente o Vp do semi-espaço (campo \"Vp na base\" ou a tabela; ≥ %.0f m/s)%s.",
          cMaxPick, vsTop, vsTop < s.vsMax ? String.format( Locale.US, "Vp/1,2 com Vp = %.0f m/s", m.a[nh] ) : "Vs máx",
          Math.ceil( 1.5 * cMaxPick / 100 ) * 100, vsTop < s.vsMax ? "" : " ou o Vs máx" ) );
    }
    catch( IllegalArgumentException ex ) { JOptionPane.showMessageDialog( this, ex.getMessage(), "Inversão de Vs", JOptionPane.WARNING_MESSAGE ); return; }
    myStart = m;
    myResult = null;
    final double[] f = myF.clone(), c = myC.clone();
    myStopFlag = new AtomicBoolean( false );
    final AtomicBoolean stop = myStopFlag;
    myRun.setEnabled( false ); myStop.setEnabled( true );
    myStatus.setText( "Calculando a curva do modelo inicial..." );
    final long t0 = System.currentTimeMillis();
    Thread th = new Thread( () -> {
      try {
        csInversionVs.Result r = csInversionVs.invert( m, f, c, s, ( it, cur ) -> SwingUtilities.invokeLater( () -> {
          if( it == 0 ) myCStart = cur.cCalc;
          myResult = cur;
          myStatus.setText( String.format( Locale.US, "Iteração %d de %d: erro RMS %.2f%%%s   (%.0f s)", it, s.iters, 100 * cur.rms,
              cur.nMissing > 0 ? String.format( "  — %d frequência(s) sem modo fundamental", cur.nMissing ) : "", ( System.currentTimeMillis() - t0 ) / 1000.0 ) );
          showResult( cur );
        } ), stop );
        SwingUtilities.invokeLater( () -> {
          myResult = r;
          showResult( r );
          myStatus.setText( String.format( Locale.US, "Fim (%s): %d iterações, erro RMS %.2f%%%s   (%.0f s)", r.stopReason, r.iters, 100 * r.rms,
              r.nMissing > 0 ? String.format( "  — %d frequência(s) sem modo fundamental", r.nMissing ) : "", ( System.currentTimeMillis() - t0 ) / 1000.0 ) );
          myRun.setEnabled( true ); myStop.setEnabled( false );
        } );
      }
      catch( Throwable ex ) {
        SwingUtilities.invokeLater( () -> {
          myRun.setEnabled( true ); myStop.setEnabled( false );
          myStatus.setText( "Erro: " + ex );
        } );
      }
    }, "inversao-vs" );
    th.setDaemon( true );
    th.start();
  }

  private void showResult( csInversionVs.Result r ) {
    for( int i = 0; i < myTable.getRowCount() && i < r.model.b.length; i++ ) myTable.setValueAt( r0( r.model.b[i] ), i, 6 );
    myCurveSink.accept( new double[][]{ myF.clone(), r.cCalc.clone() } );
    myCurvePlot.repaint(); myProfilePlot.repaint();
  }

  private void saveCsv() {
    if( myResult == null ) { JOptionPane.showMessageDialog( this, "Rode a inversão primeiro." ); return; }
    File dir = csTomo.saveDir();               // folder of the supergather the curve came from
    JFileChooser fc = new JFileChooser( dir );
    fc.setFileFilter( new FileNameExtensionFilter( "CSV (*.csv)", "csv" ) );
    fc.setSelectedFile( new File( dir, "inversao_vs.csv" ) );
    if( fc.showSaveDialog( this ) != JFileChooser.APPROVE_OPTION ) return;
    File file = fc.getSelectedFile();
    if( !file.getName().toLowerCase().endsWith( ".csv" ) ) file = new File( file.getPath() + ".csv" );
    csScholte.Model m = myResult.model;
    try( PrintWriter w = new PrintWriter( file, "UTF-8" ) ) {
      w.println( "# Inversão de Vs (Vp e densidade fixos) — " + myTitle );
      w.println( String.format( Locale.US, "# lâmina d'água %.1f m, Vp água %.1f m/s, ρ água %.1f kg/m3; erro RMS %.3f%%; %s, %d iterações; suavização %s",
          m.hw, m.aw, m.rw, 100 * myResult.rms, myResult.stopReason, myResult.iters, myAlpha.getText().trim() ) );
      w.println( "# modelo: profundidades abaixo do fundo do mar" );
      w.println( "camada,topo_m,base_m,espessura_m,Vp_m_s,densidade_kg_m3,Vs_inicial_m_s,Vs_invertido_m_s" );
      double z = 0;
      for( int i = 0; i <= m.n(); i++ ) {
        boolean hs = i == m.n();
        w.println( String.format( Locale.US, "%s,%.2f,%s,%s,%.1f,%.1f,%.1f,%.1f", hs ? "semi-espaco" : String.valueOf( i + 1 ), z,
            hs ? "" : String.format( Locale.US, "%.2f", z + m.h[i] ), hs ? "" : String.format( Locale.US, "%.2f", m.h[i] ),
            m.a[i], m.r[i], myStart.b[i], m.b[i] ) );
        if( !hs ) z += m.h[i];
      }
      w.println();
      w.println( "# curva: picks e velocidade de fase calculada pelo modelo invertido" );
      w.println( "frequencia_Hz,c_pick_m_s,c_inicial_m_s,c_calculada_m_s" );
      for( int i = 0; i < myF.length; i++ ) {
        w.println( String.format( Locale.US, "%.5f,%.2f,%.2f,%.2f", myF[i], myC[i], myCStart == null ? Double.NaN : myCStart[i], myResult.cCalc[i] ) );
      }
      myStatus.setText( "Salvo: " + file.getName() );
    }
    catch( IOException ex ) { JOptionPane.showMessageDialog( this, "Erro ao salvar CSV:\n" + ex.getMessage() ); }
  }

  //------------------------------------------------------------------
  private static final int ML = 64, MR = 14, MT = 24, MB = 44;
  private static final BasicStroke DASH = new BasicStroke( 1.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10f, new float[]{ 6f, 4f }, 0f );

  private abstract static class Axes extends JPanel {
    Axes() { setBackground( Color.white ); }
    double x0, x1, y0, y1;
    boolean yDown;
    int pw() { return Math.max( 20, getWidth() - ML - MR ); }
    int ph() { return Math.max( 20, getHeight() - MT - MB ); }
    int X( double v ) { return ML + (int)Math.round( ( v - x0 ) / ( x1 - x0 ) * pw() ); }
    int Y( double v ) { double t = ( v - y0 ) / ( y1 - y0 ); return yDown ? MT + (int)Math.round( t * ph() ) : MT + ph() - (int)Math.round( t * ph() ); }
    void frame( Graphics2D g, String title, String xl, String yl ) {
      FontMetrics fm = g.getFontMetrics();
      int pw = pw(), ph = ph();
      g.setColor( Color.darkGray );
      g.setStroke( new BasicStroke( 1f ) );
      g.drawRect( ML, MT, pw, ph );
      for( double v : csDispersionFC.ticks( x0, x1, Math.max( 2, pw / 70 ) ) ) {
        int x = X( v ); g.drawLine( x, MT + ph, x, MT + ph + 4 );
        String s = csDispersionFC.fmt( v ); g.drawString( s, x - fm.stringWidth( s ) / 2, MT + ph + 5 + fm.getAscent() );
      }
      for( double v : csDispersionFC.ticks( y0, y1, Math.max( 2, ph / 35 ) ) ) {
        int y = Y( v ); g.drawLine( ML - 4, y, ML, y );
        String s = csDispersionFC.fmt( v ); g.drawString( s, ML - 6 - fm.stringWidth( s ), y + fm.getAscent() / 2 - 1 );
      }
      g.drawString( xl, ML + pw / 2 - fm.stringWidth( xl ) / 2, MT + ph + 8 + 2 * fm.getHeight() - 4 );
      g.drawString( title, ML, MT - 6 );
      Graphics2D gr = (Graphics2D)g.create();
      gr.rotate( -Math.PI / 2 );
      gr.drawString( yl, -( MT + ph / 2 ) - fm.stringWidth( yl ) / 2, fm.getAscent() );
      gr.dispose();
    }
    void legend( Graphics2D g, String[] names, Color[] cols, boolean[] dashed ) {
      FontMetrics fm = g.getFontMetrics();
      int y = MT + 6 + fm.getAscent(), x = ML + pw() - 8;
      int w = 0;
      for( String s : names ) w = Math.max( w, fm.stringWidth( s ) );
      x -= w + 30;
      for( int i = 0; i < names.length; i++ ) {
        g.setColor( cols[i] );
        g.setStroke( dashed[i] ? DASH : new BasicStroke( 2f ) );
        if( names[i].startsWith( "picks" ) ) { g.drawLine( x + 8, y - fm.getAscent() / 2 - 4, x + 8, y - fm.getAscent() / 2 + 4 ); g.drawLine( x + 4, y - fm.getAscent() / 2, x + 12, y - fm.getAscent() / 2 ); }
        else g.drawLine( x, y - fm.getAscent() / 2 + 1, x + 22, y - fm.getAscent() / 2 + 1 );
        g.setColor( Color.darkGray );
        g.drawString( names[i], x + 28, y );
        y += fm.getHeight();
      }
    }
    Graphics2D setup( Graphics g0 ) {
      Graphics2D g = (Graphics2D)g0;
      g.setColor( Color.white ); g.fillRect( 0, 0, getWidth(), getHeight() );
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      return g;
    }
  }

  private final class CurvePlot extends Axes {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = setup( g0 );
      if( myF.length == 0 ) { g.setColor( Color.darkGray ); g.drawString( "Sem picks: faça picks na janela f-c e clique em \"Atualizar picks\"", ML, MT + 20 ); return; }
      double fmin = myF[0], fmax = myF[myF.length - 1], cmin = Double.MAX_VALUE, cmax = 0;
      for( double c : myC ) { cmin = Math.min( cmin, c ); cmax = Math.max( cmax, c ); }
      for( double[] cs : new double[][]{ myCStart, myResult == null ? null : myResult.cCalc } ) if( cs != null ) for( double c : cs ) if( !Double.isNaN( c ) ) { cmin = Math.min( cmin, c ); cmax = Math.max( cmax, c ); }
      double df = Math.max( 1e-6, fmax - fmin ), dc = Math.max( 1, cmax - cmin );
      x0 = Math.max( 0, fmin - 0.05 * df ); x1 = fmax + 0.05 * df; y0 = Math.max( 0, cmin - 0.08 * dc ); y1 = cmax + 0.08 * dc;
      yDown = false;
      java.awt.Shape clip = g.getClip();
      g.clipRect( ML, MT, pw(), ph() );
      if( myCStart != null ) { g.setColor( Color.gray ); g.setStroke( DASH ); line( g, myCStart ); }
      if( myResult != null ) { g.setColor( new Color( 220, 30, 30 ) ); g.setStroke( new BasicStroke( 2f ) ); line( g, myResult.cCalc ); }
      g.setStroke( new BasicStroke( 1.5f ) );
      for( int i = 0; i < myF.length; i++ ) {
        int x = X( myF[i] ), y = Y( myC[i] );
        g.setColor( Color.black ); g.drawOval( x - 5, y - 5, 10, 10 );
        g.setColor( Color.magenta ); g.drawLine( x - 4, y, x + 4, y ); g.drawLine( x, y - 4, x, y + 4 );
      }
      g.setClip( clip );
      frame( g, "Picks e curva calculada", "Frequência [Hz]", "Velocidade de fase [m/s]" );
      legend( g, new String[]{ "picks", "modelo inicial", "modelo invertido" }, new Color[]{ Color.magenta, Color.gray, new Color( 220, 30, 30 ) }, new boolean[]{ false, true, false } );
    }
    private void line( Graphics2D g, double[] c ) {
      int px = 0, py = 0; boolean have = false;
      for( int i = 0; i < myF.length; i++ ) {
        if( Double.isNaN( c[i] ) ) { have = false; continue; }
        int x = X( myF[i] ), y = Y( c[i] );
        if( have ) g.drawLine( px, py, x, y );
        g.fillOval( x - 2, y - 2, 4, 4 );
        px = x; py = y; have = true;
      }
    }
  }

  private final class ProfilePlot extends Axes {
    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = setup( g0 );
      csScholte.Model mi;
      try { mi = myStart != null ? myStart : tableModel(); }
      catch( IllegalArgumentException e ) { g.setColor( Color.darkGray ); g.drawString( "Sem modelo: clique em \"Gerar modelo inicial\"", ML, MT + 20 ); return; }
      csScholte.Model mf = myResult == null ? null : myResult.model;
      double zb = csInversionVs.depth( mi ), zEnd = zb * 1.15, vmax = 0;
      for( double v : mi.b ) vmax = Math.max( vmax, v );
      if( mf != null ) for( double v : mf.b ) vmax = Math.max( vmax, v );
      x0 = 0; x1 = vmax * 1.1; y0 = 0; y1 = zEnd; yDown = true;
      java.awt.Shape clip = g.getClip();
      g.clipRect( ML, MT, pw(), ph() );
      g.setColor( new Color( 225, 225, 225 ) );
      g.setStroke( new BasicStroke( 1f ) );
      g.drawLine( ML, Y( zb ), ML + pw(), Y( zb ) );
      g.setColor( Color.gray ); g.setStroke( DASH ); stairs( g, mi, zEnd );
      if( mf != null ) { g.setColor( new Color( 220, 30, 30 ) ); g.setStroke( new BasicStroke( 2f ) ); stairs( g, mf, zEnd ); }
      g.setClip( clip );
      frame( g, mi.hw > 0 ? String.format( Locale.US, "Perfil de Vs (abaixo do fundo; lâmina %.0f m)", mi.hw ) : "Perfil de Vs",
             "Vs [m/s]", "Profundidade abaixo do fundo [m]" );
      legend( g, new String[]{ "modelo inicial", "modelo invertido" }, new Color[]{ Color.gray, new Color( 220, 30, 30 ) }, new boolean[]{ true, false } );
    }
    private void stairs( Graphics2D g, csScholte.Model m, double zEnd ) {
      double z = 0;
      int n = m.n();
      for( int i = 0; i <= n; i++ ) {
        double zb = i < n ? z + m.h[i] : zEnd;
        int x = X( m.b[i] );
        g.drawLine( x, Y( z ), x, Y( zb ) );
        if( i < n ) g.drawLine( x, Y( zb ), X( m.b[i + 1] ), Y( zb ) );
        z = zb;
      }
    }
  }
}
