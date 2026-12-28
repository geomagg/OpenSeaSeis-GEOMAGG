/* Tomography, step 1: choice of the OBN lines and nodes of each subarray, on a map
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import java.awt.BasicStroke;
import java.awt.BorderLayout;
import java.awt.Color;
import java.awt.Component;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.FontMetrics;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.Point;
import java.awt.Rectangle;
import java.awt.RenderingHints;
import java.awt.event.InputEvent;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.awt.event.WindowAdapter;
import java.awt.event.WindowEvent;
import java.awt.geom.Path2D;
import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Map;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.BoxLayout;
import javax.swing.DefaultListCellRenderer;
import javax.swing.JButton;
import javax.swing.JColorChooser;
import javax.swing.JComboBox;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JList;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JSplitPane;
import javax.swing.JTable;
import javax.swing.JTextField;
import javax.swing.SwingUtilities;
import javax.swing.filechooser.FileNameExtensionFilter;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.DefaultTableCellRenderer;

/**
 * Menu Tomografia &gt; Seleção de OBNs e linhas: reads the lines of a folder (one .cseis per line, one trace per
 * node), shows the nodes on a map and lets the user build named subarrays: whole lines (table) or nodes picked
 * on the map (drag a rectangle: replaces; Ctrl: adds; Shift: removes; click: toggles one node). Saved as text.
 * <p>Dated lines folder (LINHAS/&lt;ANO-DIA-HORA-MIN-SEG&gt;, the new layout): no shared file -- every arranjo is a
 * folder SUPERGATHER/&lt;name&gt;/ with its node list (subarranjo.txt) and its whole inversion; Salvar writes those
 * files, Apagar deletes the folder, Abrir imports the subarrays of an old file, Salvar como exports all to one file.
 */
public final class csTomoSelectFrame extends JFrame {
  private static csTomoSelectFrame ourFrame;
  private static final Preferences PREFS = Preferences.userNodeForPackage( csTomoSelectFrame.class );

  private List<csTomo.Line> myLines = new ArrayList<csTomo.Line>();
  private final Map<Long,csTomo.Node> myNodes = new HashMap<Long,csTomo.Node>();
  private final List<csTomo.Subarray> mySubs = new ArrayList<csTomo.Subarray>();
  private csTomo.Subarray myCur;
  private File myDataDir, myFile;
  private boolean myDirty;
  /** dated folder: folder name on disk and saved nodes of each arranjo (rename / changed nodes on Salvar) */
  private final Map<csTomo.Subarray,String> myDirOf = new java.util.IdentityHashMap<csTomo.Subarray,String>();
  private final Map<csTomo.Subarray,java.util.Set<Long>> mySaved = new java.util.IdentityHashMap<csTomo.Subarray,java.util.Set<Long>>();

  private final JTextField myDirField = new JTextField( 40 );
  private final JComboBox<csTomo.Subarray> mySubCombo = new JComboBox<csTomo.Subarray>();
  private final JLabel myStats = new JLabel( " " ), myStatus = new JLabel( " " );
  private final LineModel myLineModel = new LineModel();
  private final JTable myTable = new JTable( myLineModel );
  private final MapPanel myMap = new MapPanel();

  /** Opens (or brings to front) the window */
  public static void showFrame( Component parent ) {
    if( ourFrame == null || !ourFrame.isDisplayable() ) {
      ourFrame = new csTomoSelectFrame();
      ourFrame.setLocationRelativeTo( parent );
    }
    ourFrame.setVisible( true );
    ourFrame.toFront();
  }

  private csTomoSelectFrame() {
    super( "SW Inversion — seleção de OBNs e linhas (subarranjos)" );
    setDefaultCloseOperation( DO_NOTHING_ON_CLOSE );
    addWindowListener( new WindowAdapter() {
      @Override public void windowClosing( WindowEvent e ) { if( confirmDiscard() ) dispose(); }
    } );

    JPanel r1 = row();
    r1.add( new JLabel( "Pasta das linhas (.cseis, um traço por node):" ) );
    r1.add( myDirField );
    JButton bDir = new JButton( "Escolher..." ), bRead = new JButton( "Ler pasta" );
    r1.add( bDir ); r1.add( bRead );
    myDirField.setText( PREFS.get( "dir", "" ) );

    JPanel r2 = row();
    r2.add( new JLabel( "Subarranjo:" ) );
    r2.add( mySubCombo );
    JButton bNew = new JButton( "Novo" ), bRen = new JButton( "Renomear..." ), bCol = new JButton( "Cor..." ), bClr = new JButton( "Esvaziar" ), bDel = new JButton( "Apagar" );
    for( JButton b : new JButton[]{ bNew, bRen, bCol, bClr, bDel } ) r2.add( b );
    r2.add( myStats );
    mySubCombo.setPrototypeDisplayValue( new csTomo.Subarray( "Subarranjo nome longo", Color.black ) );
    mySubCombo.setRenderer( new DefaultListCellRenderer() {
      @Override public Component getListCellRendererComponent( JList<?> l, Object v, int i, boolean s, boolean f ) {
        super.getListCellRendererComponent( l, v, i, s, f );
        if( v instanceof csTomo.Subarray ) {
          csTomo.Subarray sa = (csTomo.Subarray)v;
          setText( sa.name + "  (" + sa.keys.size() + " nodes)" );
          setIcon( new javax.swing.Icon() {
            public void paintIcon( Component c, Graphics g, int x, int y ) { g.setColor( sa.color ); g.fillRect( x, y + 1, 12, 12 ); g.setColor( Color.darkGray ); g.drawRect( x, y + 1, 12, 12 ); }
            public int getIconWidth() { return 16; }
            public int getIconHeight() { return 14; }
          } );
        }
        return this;
      }
    } );

    JPanel r3 = row();
    JButton bOpen = new JButton( "Abrir..." ), bSave = new JButton( "Salvar" ), bSaveAs = new JButton( "Salvar como..." ), bFit = new JButton( "Enquadrar" ), bHelp = new JButton( "Ajuda" );
    for( JButton b : new JButton[]{ bOpen, bSave, bSaveAs, bFit, bHelp } ) r3.add( b );
    r3.add( new JLabel( "  Mapa: arraste = seleciona (Ctrl soma, Shift tira) | clique = liga/desliga node | roda = zoom | botão direito arrastando = move" ) );

    JPanel top = new JPanel();
    top.setLayout( new BoxLayout( top, BoxLayout.Y_AXIS ) );
    for( javax.swing.JComponent c : new javax.swing.JComponent[]{ r1, r2, r3 } ) { c.setAlignmentX( 0f ); top.add( c ); }

    myTable.setAutoCreateRowSorter( true );
    myTable.getColumnModel().getColumn( 0 ).setPreferredWidth( 40 );
    myTable.getColumnModel().getColumn( 1 ).setPreferredWidth( 55 );
    myTable.getColumnModel().getColumn( 2 ).setPreferredWidth( 70 );
    myTable.getColumnModel().getColumn( 3 ).setPreferredWidth( 110 );
    myTable.getColumnModel().getColumn( 4 ).setPreferredWidth( 260 );
    DefaultTableCellRenderer warnR = new DefaultTableCellRenderer() {
      @Override public Component getTableCellRendererComponent( JTable t, Object v, boolean s, boolean f, int r, int c ) {
        super.getTableCellRendererComponent( t, v, s, f, r, c );
        if( !s ) setForeground( v != null && !v.toString().isEmpty() ? new Color( 190, 0, 0 ) : Color.black );
        setToolTipText( v == null || v.toString().isEmpty() ? null : v.toString() );
        return this;
      }
    };
    myTable.getColumnModel().getColumn( 4 ).setCellRenderer( warnR );
    myTable.getSelectionModel().addListSelectionListener( e -> myMap.repaint() );
    JScrollPane sp = new JScrollPane( myTable );
    sp.setPreferredSize( new Dimension( 520, 500 ) );
    myMap.setPreferredSize( new Dimension( 760, 640 ) );
    JSplitPane split = new JSplitPane( JSplitPane.HORIZONTAL_SPLIT, sp, myMap );
    split.setResizeWeight( 0.3 );

    myStatus.setBorder( BorderFactory.createEmptyBorder( 2, 8, 2, 8 ) );
    getContentPane().setLayout( new BorderLayout() );
    getContentPane().add( top, BorderLayout.NORTH );
    getContentPane().add( split, BorderLayout.CENTER );
    getContentPane().add( myStatus, BorderLayout.SOUTH );

    bDir.addActionListener( e -> chooseDir() );
    bRead.addActionListener( e -> readDir( new File( myDirField.getText().trim() ), null ) );
    myDirField.addActionListener( e -> readDir( new File( myDirField.getText().trim() ), null ) );
    bNew.addActionListener( e -> newSub() );
    bRen.addActionListener( e -> renameSub() );
    bCol.addActionListener( e -> colorSub() );
    bClr.addActionListener( e -> { if( myCur != null && !myCur.keys.isEmpty() ) { myCur.keys.clear(); changed(); } } );
    bDel.addActionListener( e -> deleteSub() );
    mySubCombo.addActionListener( e -> { myCur = (csTomo.Subarray)mySubCombo.getSelectedItem(); refresh(); } );
    bOpen.addActionListener( e -> openFile() );
    bSave.addActionListener( e -> save( false ) );
    bSaveAs.addActionListener( e -> save( true ) );
    bFit.addActionListener( e -> { myMap.fit(); myMap.repaint(); } );
    bHelp.addActionListener( e -> csClockHelp.showTomografia( this ) );

    pack();
    String last = PREFS.get( "file", "" );
    File d0 = new File( myDirField.getText().trim() );
    if( !myDirField.getText().trim().isEmpty() && csTomo.isDated( d0 ) && d0.isDirectory() ) readDir( d0, null );
    else if( !last.isEmpty() && new File( last ).isFile() ) loadFile( new File( last ) );
    else if( !myDirField.getText().trim().isEmpty() && d0.isDirectory() ) readDir( d0, null );
  }
  private static JPanel row() { return new JPanel( new FlowLayout( FlowLayout.LEFT, 6, 1 ) ); }

  //------------------------------------------------------------------
  private void chooseDir() {
    JFileChooser fc = new JFileChooser( myDirField.getText().trim().isEmpty() ? null : new File( myDirField.getText().trim() ) );
    fc.setFileSelectionMode( JFileChooser.DIRECTORIES_ONLY );
    fc.setDialogTitle( "Pasta com um .cseis por linha (ex.: DATA/LINHAS/2019-045-12-00-00)" );
    if( fc.showOpenDialog( this ) != JFileChooser.APPROVE_OPTION ) return;
    myDirField.setText( fc.getSelectedFile().getAbsolutePath() );
    readDir( fc.getSelectedFile(), null );
  }

  /** Reads the folder in the background; then 'after' (may be null) on the EDT */
  private void readDir( File dir, Runnable after ) {
    if( !dir.isDirectory() ) { JOptionPane.showMessageDialog( this, "Pasta não encontrada:\n" + dir, "SW Inversion", JOptionPane.WARNING_MESSAGE ); return; }
    if( after == null && csTomo.isDated( dir ) && !confirmDiscard() ) return;
    myStatus.setText( "Lendo " + dir + " ..." );
    setCursor( java.awt.Cursor.getPredefinedCursor( java.awt.Cursor.WAIT_CURSOR ) );
    Thread th = new Thread( () -> {
      List<String> err = new ArrayList<String>();
      List<csTomo.Line> lines;
      try {
        cseis.jni.csNativeLibrary.load();
        lines = csTomo.scanFolder( dir, ( i, n, f ) -> { SwingUtilities.invokeLater( () -> myStatus.setText( "Lendo " + f + " (" + ( i + 1 ) + "/" + n + ")" ) ); return true; }, err );
      }
      catch( Throwable t ) { lines = new ArrayList<csTomo.Line>(); err.add( t.toString() ); }
      final List<csTomo.Line> res = lines;
      SwingUtilities.invokeLater( () -> {
        setCursor( null );
        myLines = res;
        myNodes.clear();
        for( csTomo.Line L : myLines ) for( csTomo.Node n : L.nodes ) myNodes.put( n.key(), n );
        myDataDir = dir;
        PREFS.put( "dir", dir.getAbsolutePath() );
        int nn = 0, nw = 0;
        for( csTomo.Line L : myLines ) { nn += L.nodes.size(); if( !L.warning.isEmpty() ) nw++; }
        myStatus.setText( String.format( "%d linhas, %d nodes em %s%s%s", myLines.size(), nn, dir.getName(),
            nw > 0 ? String.format( "  —  %d linha(s) com aviso (em vermelho na tabela)", nw ) : "",
            err.isEmpty() ? "" : "  —  " + err.size() + " arquivo(s) não lido(s): " + String.join( "; ", err ) ) );
        if( after == null && csTomo.isDated( dir ) ) loadArranjos();
        myMap.fit();
        refresh();
        if( after != null ) after.run();
      } );
    }, "tomo-leitura" );
    th.setDaemon( true );
    th.start();
  }

  private boolean dated() { return csTomo.isDated( myDataDir ); }

  /** Dated folder: the arranjos of SUPERGATHER become the subarrays of the window */
  private void loadArranjos() {
    List<String> err = new ArrayList<String>();
    List<csTomo.Subarray> l = csTomo.loadArranjos( myDataDir, err );
    mySubs.clear(); mySubCombo.removeAllItems(); myDirOf.clear(); mySaved.clear();
    for( csTomo.Subarray s : l ) {
      mySubs.add( s ); mySubCombo.addItem( s );
      myDirOf.put( s, s.name ); mySaved.put( s, new java.util.HashSet<Long>( s.keys ) );
    }
    myCur = mySubs.isEmpty() ? null : mySubs.get( 0 );
    if( myCur != null ) mySubCombo.setSelectedItem( myCur );
    myFile = null;
    myDirty = false;
    myStatus.setText( myStatus.getText() + "  —  " + mySubs.size() + " arranjo(s) em " + csTomo.resultsDir( myDataDir ).getName()
        + ( err.isEmpty() ? "" : "  —  não lidos: " + String.join( "; ", err ) ) );
  }
  /** A new name: unique among the subarrays and, in a dated folder, a free folder name */
  private String freeName( String base ) {
    String b = dated() ? csTomo.safeName( base ) : base, n = b;
    for( int k = 2; nameTaken( n, null ); k++ ) n = b + "_" + k;
    return n;
  }
  private boolean nameTaken( String n, csTomo.Subarray self ) {
    for( csTomo.Subarray s : mySubs ) if( s != self && s.name.equals( n ) ) return true;
    return dated() && new File( csTomo.resultsDir( myDataDir ), n ).exists() && !( self != null && n.equals( myDirOf.get( self ) ) );
  }

  //------------------------------------------------------------------ subarrays
  private void newSub() {
    String name = JOptionPane.showInputDialog( this, "Nome do subarranjo:", freeName( "S" + ( mySubs.size() + 1 ) ) );
    if( name == null || name.trim().isEmpty() ) return;
    name = dated() ? csTomo.safeName( name ) : name.trim();
    if( nameTaken( name, null ) ) { JOptionPane.showMessageDialog( this, "Já existe o subarranjo (ou a pasta) \"" + name + "\"." ); return; }
    csTomo.Subarray s = new csTomo.Subarray( name, csTomo.COLORS[mySubs.size() % csTomo.COLORS.length] );
    mySubs.add( s );
    mySubCombo.addItem( s );
    mySubCombo.setSelectedItem( s );
    changed();
  }
  private csTomo.Subarray ensureSub() {
    if( myCur == null ) {
      csTomo.Subarray s = new csTomo.Subarray( freeName( "S" + ( mySubs.size() + 1 ) ), csTomo.COLORS[mySubs.size() % csTomo.COLORS.length] );
      mySubs.add( s ); mySubCombo.addItem( s ); mySubCombo.setSelectedItem( s );
      myCur = s;
    }
    return myCur;
  }
  private void renameSub() {
    if( myCur == null ) return;
    if( dated() && myDirOf.containsKey( myCur ) ) {
      File d = new File( csTomo.resultsDir( myDataDir ), myDirOf.get( myCur ) );
      String[] fs = d.list();
      if( fs != null && !( fs.length == 0 || ( fs.length == 1 && fs[0].equals( csTomo.SUB_FILE ) ) ) ) {
        JOptionPane.showMessageDialog( this, "O arranjo \"" + myCur.name + "\" já tem resultados em\n" + d
            + "\ne os arquivos guardam esse caminho: para outro nome, crie um arranjo novo." );
        return;
      }
    }
    String name = JOptionPane.showInputDialog( this, "Novo nome:", myCur.name );
    if( name == null || name.trim().isEmpty() ) return;
    name = dated() ? csTomo.safeName( name ) : name.trim();
    if( dated() && nameTaken( name, myCur ) ) { JOptionPane.showMessageDialog( this, "Já existe o subarranjo (ou a pasta) \"" + name + "\"." ); return; }
    myCur.name = name;
    mySubCombo.repaint();
    changed();
  }
  private void colorSub() {
    if( myCur == null ) return;
    Color c = JColorChooser.showDialog( this, "Cor do subarranjo " + myCur.name, myCur.color );
    if( c != null ) { myCur.color = c; changed(); }
  }
  private void deleteSub() {
    if( myCur == null ) return;
    File d = dated() && myDirOf.containsKey( myCur ) ? new File( csTomo.resultsDir( myDataDir ), myDirOf.get( myCur ) ) : null;
    String txt = "Apagar o subarranjo \"" + myCur.name + "\" (" + myCur.keys.size() + " nodes)?";
    if( d != null && d.isDirectory() ) txt += String.format( Locale.US, "\n\nApaga a pasta do arranjo (nodes, correlação, supergather, filtro, curva, inversão, picks, mapas):\n  %s (%.1f MB)\n\nIsso não pode ser desfeito.",
        d, csTomo.treeSize( d ) / 1048576.0 );
    if( JOptionPane.showConfirmDialog( this, txt, "SW Inversion", JOptionPane.YES_NO_OPTION ) != JOptionPane.YES_OPTION ) return;
    if( d != null && d.isDirectory() ) {
      try { csTomo.deleteTree( d ); }
      catch( IOException e ) { JOptionPane.showMessageDialog( this, "Não foi possível apagar " + d + ":\n" + e.getMessage() ); return; }
    }
    myDirOf.remove( myCur ); mySaved.remove( myCur );
    mySubs.remove( myCur );
    mySubCombo.removeItem( myCur );
    myCur = (csTomo.Subarray)mySubCombo.getSelectedItem();
    if( d != null ) refresh(); else changed();
  }

  /** Adds (add = true) or removes the nodes in the current subarray */
  private void apply( List<csTomo.Node> nodes, boolean add, boolean replace ) {
    csTomo.Subarray s = ensureSub();
    if( replace ) s.keys.clear();
    for( csTomo.Node n : nodes ) { if( add ) s.keys.add( n.key() ); else s.keys.remove( n.key() ); }
    changed();
  }
  private void changed() { myDirty = true; refresh(); }
  private void refresh() {
    myLineModel.fireTableDataChanged();
    mySubCombo.repaint();
    if( myCur == null ) myStats.setText( "  (crie um subarranjo com Novo, ou marque uma linha)" );
    else {
      List<csTomo.Node> ns = curNodes();
      double[] st = csTomo.stats( ns );
      int missing = myCur.keys.size() - ns.size();
      myStats.setText( String.format( Locale.US, "  %d nodes, %d linhas, abertura %.1f km, espaçamento típico %.0f m, %d pares%s",
          ns.size(), (int)st[0], st[1] / 1000, st[2], ns.size() * ( ns.size() - 1 ) / 2, missing > 0 ? String.format( ", %d fora da pasta lida", missing ) : "" ) );
    }
    setTitle( "SW Inversion — seleção de OBNs e linhas (subarranjos)" + ( dated() ? " — " + myDataDir.getName() + "/" + csTomo.SUPER_DIR
        : myFile != null ? " — " + myFile.getName() : "" ) + ( myDirty ? " *" : "" ) );
    myMap.repaint();
  }
  private List<csTomo.Node> curNodes() {
    List<csTomo.Node> l = new ArrayList<csTomo.Node>();
    if( myCur != null ) for( long k : myCur.keys ) { csTomo.Node n = myNodes.get( k ); if( n != null ) l.add( n ); }
    return l;
  }

  //------------------------------------------------------------------ file
  private boolean confirmDiscard() {
    if( !myDirty ) return true;
    int r = JOptionPane.showConfirmDialog( this, "Os subarranjos foram alterados. Salvar antes?", "SW Inversion", JOptionPane.YES_NO_CANCEL_OPTION );
    if( r == JOptionPane.CANCEL_OPTION || r == JOptionPane.CLOSED_OPTION ) return false;
    return r == JOptionPane.NO_OPTION || save( false );
  }
  private boolean save( boolean ask ) {
    if( dated() ) return ask ? exportAll() : saveDated();
    if( mySubs.isEmpty() ) { JOptionPane.showMessageDialog( this, "Não há subarranjos para salvar." ); return false; }
    File f = myFile;
    if( ask || f == null ) {
      JFileChooser fc = new JFileChooser( f != null ? f.getParentFile() : myDataDir );
      fc.setFileFilter( new FileNameExtensionFilter( "Subarranjos (*.txt)", "txt" ) );
      fc.setSelectedFile( f != null ? f : new File( myDataDir != null ? myDataDir : new File( "." ), "subarranjos_tomografia.txt" ) );
      if( fc.showSaveDialog( this ) != JFileChooser.APPROVE_OPTION ) return false;
      f = fc.getSelectedFile();
      if( !f.getName().toLowerCase( Locale.ROOT ).endsWith( ".txt" ) ) f = new File( f.getPath() + ".txt" );
    }
    try { csTomo.save( f, myDataDir, mySubs, myNodes ); }
    catch( Exception e ) { JOptionPane.showMessageDialog( this, "Erro ao salvar:\n" + e.getMessage() ); return false; }
    myFile = f;
    PREFS.put( "file", f.getAbsolutePath() );
    myDirty = false;
    myStatus.setText( "Salvo: " + f );
    refresh();
    return true;
  }
  /** Dated folder: every arranjo -&gt; SUPERGATHER/&lt;name&gt;/subarranjo.txt (a renamed one moves its folder, which holds only its node list) */
  private boolean saveDated() {
    File root = csTomo.resultsDir( myDataDir );
    List<String> stale = new ArrayList<String>();
    try {
      for( csTomo.Subarray s : mySubs ) {
        String old = myDirOf.get( s );
        if( old != null && !old.equals( s.name ) && new File( root, old ).isDirectory() )
          Files.move( new File( root, old ).toPath(), new File( root, s.name ).toPath() );
        java.util.Set<Long> sv = mySaved.get( s );
        if( sv != null && !sv.equals( new java.util.HashSet<Long>( s.keys ) ) && new File( new File( root, s.name ), "pares.cseis" ).isFile() ) stale.add( s.name );
        csTomo.saveArranjo( myDataDir, s, myNodes );
        myDirOf.put( s, s.name ); mySaved.put( s, new java.util.HashSet<Long>( s.keys ) );
      }
    }
    catch( Exception e ) { JOptionPane.showMessageDialog( this, "Erro ao salvar:\n" + e.getMessage() ); return false; }
    myDirty = false;
    myStatus.setText( "Salvo: " + mySubs.size() + " arranjo(s) em " + root );
    refresh();
    if( !stale.isEmpty() ) JOptionPane.showMessageDialog( this, "Os nodes de " + String.join( ", ", stale ) + " mudaram, mas a pasta já tem correlação:\n"
        + "pares, supergather e o que veio depois são dos nodes antigos. Refaça a correlação." );
    return true;
  }
  /** Dated folder, Salvar como: all arranjos in one file (the old format), beside the lines */
  private boolean exportAll() {
    if( mySubs.isEmpty() ) { JOptionPane.showMessageDialog( this, "Não há subarranjos para salvar." ); return false; }
    JFileChooser fc = new JFileChooser( myDataDir );
    fc.setDialogTitle( "Exportar todos os subarranjos num arquivo" );
    fc.setFileFilter( new FileNameExtensionFilter( "Subarranjos (*.txt)", "txt" ) );
    fc.setSelectedFile( new File( myDataDir, "subarranjos_todos.txt" ) );
    if( fc.showSaveDialog( this ) != JFileChooser.APPROVE_OPTION ) return false;
    File f = fc.getSelectedFile();
    if( !f.getName().toLowerCase( Locale.ROOT ).endsWith( ".txt" ) ) f = new File( f.getPath() + ".txt" );
    if( !saveDated() ) return false;
    try { csTomo.save( f, myDataDir, mySubs, myNodes ); }
    catch( Exception e ) { JOptionPane.showMessageDialog( this, "Erro ao salvar:\n" + e.getMessage() ); return false; }
    myStatus.setText( "Exportado: " + f );
    return true;
  }
  /** Dated folder, Abrir: the subarrays of an old file become new arranjos of this folder */
  private void importFile( File f ) {
    csTomo.Loaded L;
    try { L = csTomo.load( f ); }
    catch( Exception e ) { JOptionPane.showMessageDialog( this, "Erro ao abrir " + f.getName() + ":\n" + e.getMessage() ); return; }
    List<String> names = new ArrayList<String>();
    for( csTomo.Subarray s : L.subs ) {
      s.name = freeName( s.name );
      mySubs.add( s ); mySubCombo.addItem( s );
      names.add( s.name );
    }
    if( names.isEmpty() ) { JOptionPane.showMessageDialog( this, "Nenhum subarranjo em " + f.getName() ); return; }
    myCur = L.subs.get( 0 );
    mySubCombo.setSelectedItem( myCur );
    changed();
    JOptionPane.showMessageDialog( this, names.size() + " subarranjo(s) de " + f.getName() + ": " + String.join( ", ", names )
        + "\n\nSalvar grava cada um em " + csTomo.resultsDir( myDataDir ) + "/<nome>/" + csTomo.SUB_FILE );
  }
  private void openFile() {
    if( dated() ) {
      JFileChooser fc = new JFileChooser( myDataDir );
      fc.setDialogTitle( "Importar subarranjos de um arquivo" );
      fc.setFileFilter( new FileNameExtensionFilter( "Subarranjos (*.txt)", "txt" ) );
      if( fc.showOpenDialog( this ) == JFileChooser.APPROVE_OPTION ) importFile( fc.getSelectedFile() );
      return;
    }
    if( !confirmDiscard() ) return;
    JFileChooser fc = new JFileChooser( myFile != null ? myFile.getParentFile() : myDataDir );
    fc.setFileFilter( new FileNameExtensionFilter( "Subarranjos (*.txt)", "txt" ) );
    if( fc.showOpenDialog( this ) != JFileChooser.APPROVE_OPTION ) return;
    loadFile( fc.getSelectedFile() );
  }
  private void loadFile( File f ) {
    csTomo.Loaded L;
    try { L = csTomo.load( f ); }
    catch( Exception e ) { JOptionPane.showMessageDialog( this, "Erro ao abrir " + f.getName() + ":\n" + e.getMessage() ); return; }
    Runnable put = () -> {
      mySubs.clear(); mySubCombo.removeAllItems();
      for( csTomo.Subarray s : L.subs ) { mySubs.add( s ); mySubCombo.addItem( s ); }
      myCur = mySubs.isEmpty() ? null : mySubs.get( 0 );
      if( myCur != null ) mySubCombo.setSelectedItem( myCur );
      myFile = f;
      PREFS.put( "file", f.getAbsolutePath() );
      myDirty = false;
      refresh();
      myStatus.setText( myStatus.getText() + "  —  aberto: " + f.getName() + " (" + mySubs.size() + " subarranjo(s))" );
    };
    if( L.dataDir != null && L.dataDir.isDirectory() && !L.dataDir.equals( myDataDir ) ) {
      myDirField.setText( L.dataDir.getAbsolutePath() );
      readDir( L.dataDir, put );
    }
    else put.run();
  }

  //------------------------------------------------------------------ lines table
  private final class LineModel extends AbstractTableModel {
    private final String[] cols = { "Usar", "Linha", "Nodes", "Arquivo", "Aviso" };
    @Override public int getRowCount() { return myLines.size(); }
    @Override public int getColumnCount() { return cols.length; }
    @Override public String getColumnName( int c ) { return cols[c]; }
    @Override public Class<?> getColumnClass( int c ) { return c == 0 ? Boolean.class : c == 1 ? Integer.class : String.class; }
    @Override public boolean isCellEditable( int r, int c ) { return c == 0; }
    int inCur( csTomo.Line L ) { int k = 0; if( myCur != null ) for( csTomo.Node n : L.nodes ) if( myCur.keys.contains( n.key() ) ) k++; return k; }
    @Override public Object getValueAt( int r, int c ) {
      csTomo.Line L = myLines.get( r );
      switch( c ) {
        case 0: { int k = inCur( L ); return k > 0 && k == L.nodes.size(); }
        case 1: return L.line;
        case 2: { int k = inCur( L ); return k == 0 ? String.valueOf( L.nodes.size() ) : k + " de " + L.nodes.size(); }
        case 3: return L.file.getName();
        default: return L.warning;
      }
    }
    @Override public void setValueAt( Object v, int r, int c ) {
      if( c != 0 ) return;
      apply( myLines.get( r ).nodes, Boolean.TRUE.equals( v ), false );
    }
  }
  private LinkedHashSet<Integer> selectedLines() {
    LinkedHashSet<Integer> s = new LinkedHashSet<Integer>();
    for( int v : myTable.getSelectedRows() ) s.add( myLines.get( myTable.convertRowIndexToModel( v ) ).line );
    return s;
  }

  //------------------------------------------------------------------ map
  private final class MapPanel extends JPanel {
    private static final int M = 50;
    double cx, cy, scale = 1;          // centre [m] and pixels per metre
    Point dragA, dragB, panFrom;
    double panCx, panCy;
    MapPanel() {
      setBackground( Color.white );
      MouseAdapter ma = new MouseAdapter() {
        @Override public void mousePressed( MouseEvent e ) {
          if( SwingUtilities.isRightMouseButton( e ) || SwingUtilities.isMiddleMouseButton( e ) ) { panFrom = e.getPoint(); panCx = cx; panCy = cy; }
          else if( SwingUtilities.isLeftMouseButton( e ) ) { dragA = e.getPoint(); dragB = null; }
        }
        @Override public void mouseDragged( MouseEvent e ) {
          if( panFrom != null ) { cx = panCx - ( e.getX() - panFrom.x ) / scale; cy = panCy + ( e.getY() - panFrom.y ) / scale; repaint(); }
          else if( dragA != null ) { dragB = e.getPoint(); repaint(); }
        }
        @Override public void mouseReleased( MouseEvent e ) {
          if( panFrom != null ) { panFrom = null; return; }
          if( dragA == null ) return;
          Point a = dragA, b = dragB;
          dragA = dragB = null;
          boolean ctrl = ( e.getModifiersEx() & InputEvent.CTRL_DOWN_MASK ) != 0, shift = ( e.getModifiersEx() & InputEvent.SHIFT_DOWN_MASK ) != 0;
          if( b == null || Math.abs( b.x - a.x ) + Math.abs( b.y - a.y ) < 5 ) {
            csTomo.Node n = nearest( e.getX(), e.getY(), 10 );
            if( n != null ) apply( java.util.Collections.singletonList( n ), myCur == null || !myCur.keys.contains( n.key() ), false );
            repaint();
            return;
          }
          Rectangle r = new Rectangle( Math.min( a.x, b.x ), Math.min( a.y, b.y ), Math.abs( b.x - a.x ), Math.abs( b.y - a.y ) );
          List<csTomo.Node> in = new ArrayList<csTomo.Node>();
          for( csTomo.Node n : myNodes.values() ) if( r.contains( X( n.x ), Y( n.y ) ) ) in.add( n );
          apply( in, !shift, !ctrl && !shift );
        }
        @Override public void mouseMoved( MouseEvent e ) {
          csTomo.Node n = nearest( e.getX(), e.getY(), 10 );
          if( n == null ) { setToolTipText( null ); return; }
          StringBuilder sb = new StringBuilder();
          for( csTomo.Subarray s : mySubs ) if( s.keys.contains( n.key() ) ) sb.append( sb.length() == 0 ? "" : ", " ).append( s.name );
          setToolTipText( String.format( Locale.US, "%s   E %.0f  N %.0f   %s", n.label(), n.x, n.y, sb.length() == 0 ? "(em nenhum subarranjo)" : "subarranjos: " + sb ) );
        }
        @Override public void mouseWheelMoved( MouseWheelEvent e ) {
          double f = Math.pow( 1.15, -e.getPreciseWheelRotation() );
          double mx = xm( e.getX() ), my = ym( e.getY() );
          scale *= f;
          cx = mx - ( e.getX() - getWidth() / 2.0 ) / scale;
          cy = my + ( e.getY() - getHeight() / 2.0 ) / scale;
          repaint();
        }
      };
      addMouseListener( ma ); addMouseMotionListener( ma ); addMouseWheelListener( ma );
      setToolTipText( "" );
    }
    int X( double x ) { return (int)Math.round( getWidth() / 2.0 + ( x - cx ) * scale ); }
    int Y( double y ) { return (int)Math.round( getHeight() / 2.0 - ( y - cy ) * scale ); }
    double xm( int px ) { return cx + ( px - getWidth() / 2.0 ) / scale; }
    double ym( int py ) { return cy - ( py - getHeight() / 2.0 ) / scale; }
    void fit() {
      if( myNodes.isEmpty() ) return;
      double x0 = Double.MAX_VALUE, x1 = -Double.MAX_VALUE, y0 = Double.MAX_VALUE, y1 = -Double.MAX_VALUE;
      for( csTomo.Node n : myNodes.values() ) { x0 = Math.min( x0, n.x ); x1 = Math.max( x1, n.x ); y0 = Math.min( y0, n.y ); y1 = Math.max( y1, n.y ); }
      cx = 0.5 * ( x0 + x1 ); cy = 0.5 * ( y0 + y1 );
      int w = Math.max( 200, getWidth() > 0 ? getWidth() : getPreferredSize().width ), h = Math.max( 200, getHeight() > 0 ? getHeight() : getPreferredSize().height );
      scale = Math.min( ( w - 2 * M ) / Math.max( 1, x1 - x0 ), ( h - 2 * M ) / Math.max( 1, y1 - y0 ) );
    }
    csTomo.Node nearest( int px, int py, int maxPx ) {
      csTomo.Node best = null; double bd = maxPx * maxPx;
      for( csTomo.Node n : myNodes.values() ) { double dx = X( n.x ) - px, dy = Y( n.y ) - py, d = dx * dx + dy * dy; if( d < bd ) { bd = d; best = n; } }
      return best;
    }

    @Override protected void paintComponent( Graphics g0 ) {
      super.paintComponent( g0 );
      Graphics2D g = (Graphics2D)g0;
      g.setRenderingHint( RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON );
      FontMetrics fm = g.getFontMetrics();
      if( myNodes.isEmpty() ) { g.setColor( Color.darkGray ); g.drawString( "Escolha a pasta das linhas (ex.: DATA/OBN) e clique em \"Ler pasta\".", 20, 30 ); return; }
      if( scale <= 0 || Double.isNaN( scale ) ) fit();
      drawGrid( g, fm );
      // other subarrays: outline (convex hull)
      for( csTomo.Subarray s : mySubs ) {
        if( s == myCur ) continue;
        Path2D hull = hull( s );
        if( hull == null ) continue;
        g.setColor( new Color( s.color.getRed(), s.color.getGreen(), s.color.getBlue(), 40 ) ); g.fill( hull );
        g.setColor( s.color ); g.setStroke( new BasicStroke( 1.5f ) ); g.draw( hull );
      }
      if( myCur != null ) {
        Path2D hull = hull( myCur );
        if( hull != null ) {
          g.setColor( new Color( myCur.color.getRed(), myCur.color.getGreen(), myCur.color.getBlue(), 35 ) ); g.fill( hull );
          g.setColor( myCur.color ); g.setStroke( new BasicStroke( 2.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10f, new float[]{ 8f, 4f }, 0f ) ); g.draw( hull );
        }
      }
      // lines
      LinkedHashSet<Integer> sel = selectedLines();
      for( csTomo.Line L : myLines ) {
        boolean hi = sel.contains( L.line ), warn = !L.warning.isEmpty();
        g.setColor( hi ? Color.black : warn ? new Color( 200, 60, 60 ) : new Color( 170, 170, 170 ) );
        g.setStroke( hi ? new BasicStroke( 2.5f ) : warn ? new BasicStroke( 1f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_MITER, 10f, new float[]{ 4f, 3f }, 0f ) : new BasicStroke( 1f ) );
        for( int i = 1; i < L.nodes.size(); i++ ) {
          csTomo.Node a = L.nodes.get( i - 1 ), b = L.nodes.get( i );
          g.drawLine( X( a.x ), Y( a.y ), X( b.x ), Y( b.y ) );
        }
        csTomo.Node f = L.nodes.get( 0 ), l = L.nodes.get( L.nodes.size() - 1 );
        double dx = f.x - l.x, dy = f.y - l.y, d = Math.hypot( dx, dy );
        int lx = X( f.x ) + ( d > 0 ? (int)Math.round( 14 * dx / d ) : 6 ), ly = Y( f.y ) - ( d > 0 ? (int)Math.round( 14 * dy / d ) : 0 );
        String s = String.valueOf( L.line );
        g.setColor( hi ? Color.black : warn ? new Color( 190, 0, 0 ) : Color.darkGray );
        g.drawString( s, lx - fm.stringWidth( s ) / 2, ly + fm.getAscent() / 2 - 1 );
      }
      // nodes
      g.setStroke( new BasicStroke( 1f ) );
      int rr = 4;
      for( csTomo.Node n : myNodes.values() ) {
        int x = X( n.x ), y = Y( n.y );
        if( x < -10 || y < -10 || x > getWidth() + 10 || y > getHeight() + 10 ) continue;
        boolean inCur = myCur != null && myCur.keys.contains( n.key() );
        Color other = null;
        for( csTomo.Subarray s : mySubs ) if( s != myCur && s.keys.contains( n.key() ) ) { other = s.color; break; }
        if( inCur ) { g.setColor( myCur.color ); g.fillOval( x - rr - 1, y - rr - 1, 2 * rr + 2, 2 * rr + 2 ); g.setColor( Color.black ); g.drawOval( x - rr - 1, y - rr - 1, 2 * rr + 2, 2 * rr + 2 ); }
        else {
          g.setColor( Color.white ); g.fillOval( x - rr, y - rr, 2 * rr, 2 * rr );
          g.setColor( other != null ? other : Color.gray ); g.drawOval( x - rr, y - rr, 2 * rr, 2 * rr );
        }
      }
      if( dragA != null && dragB != null ) {
        g.setColor( new Color( 0, 0, 0, 30 ) );
        Rectangle r = new Rectangle( Math.min( dragA.x, dragB.x ), Math.min( dragA.y, dragB.y ), Math.abs( dragB.x - dragA.x ), Math.abs( dragB.y - dragA.y ) );
        g.fill( r ); g.setColor( Color.black ); g.draw( r );
      }
      // scale bar
      double km = niceKm( 120 / scale / 1000 );
      int bw = (int)Math.round( km * 1000 * scale ), bx = 16, by = getHeight() - 16;
      g.setColor( Color.white ); g.fillRect( bx - 4, by - fm.getHeight() - 6, bw + 8 + fm.stringWidth( " 00 km" ), fm.getHeight() + 10 );
      g.setColor( Color.black ); g.setStroke( new BasicStroke( 2f ) ); g.drawLine( bx, by, bx + bw, by );
      g.drawLine( bx, by - 4, bx, by + 2 ); g.drawLine( bx + bw, by - 4, bx + bw, by + 2 );
      g.drawString( csDispersionFC.fmt( km ) + " km", bx + bw + 6, by + fm.getAscent() / 2 - 2 );
    }
    private double niceKm( double v ) { double m = Math.pow( 10, Math.floor( Math.log10( v ) ) ); for( double k : new double[]{ 1, 2, 5, 10 } ) if( k * m >= v ) return k * m; return 10 * m; }
    private void drawGrid( Graphics2D g, FontMetrics fm ) {
      double x0 = xm( 0 ) / 1000, x1 = xm( getWidth() ) / 1000, y0 = ym( getHeight() ) / 1000, y1 = ym( 0 ) / 1000;
      g.setStroke( new BasicStroke( 1f ) );
      for( double v : csDispersionFC.ticks( x0, x1, Math.max( 2, getWidth() / 110 ) ) ) {
        int x = X( v * 1000 ); g.setColor( new Color( 235, 235, 235 ) ); g.drawLine( x, 0, x, getHeight() );
        g.setColor( Color.gray ); String s = "E " + csDispersionFC.fmt( v ); g.drawString( s, x + 2, fm.getAscent() + 2 );
      }
      for( double v : csDispersionFC.ticks( y0, y1, Math.max( 2, getHeight() / 80 ) ) ) {
        int y = Y( v * 1000 ); g.setColor( new Color( 235, 235, 235 ) ); g.drawLine( 0, y, getWidth(), y );
        g.setColor( Color.gray ); g.drawString( "N " + csDispersionFC.fmt( v ), 2, y - 2 );
      }
    }
    /** Convex hull of the nodes of a subarray (screen), null if fewer than 3 */
    private Path2D hull( csTomo.Subarray s ) {
      List<double[]> p = new ArrayList<double[]>();
      for( long k : s.keys ) { csTomo.Node n = myNodes.get( k ); if( n != null ) p.add( new double[]{ X( n.x ), Y( n.y ) } ); }
      if( p.size() < 3 ) return null;
      p.sort( ( a, b ) -> a[0] != b[0] ? Double.compare( a[0], b[0] ) : Double.compare( a[1], b[1] ) );
      int n = p.size(), k = 0;
      double[][] h = new double[2 * n][];
      for( int i = 0; i < n; i++ ) { while( k >= 2 && cross( h[k - 2], h[k - 1], p.get( i ) ) <= 0 ) k--; h[k++] = p.get( i ); }
      for( int i = n - 2, t = k + 1; i >= 0; i-- ) { while( k >= t && cross( h[k - 2], h[k - 1], p.get( i ) ) <= 0 ) k--; h[k++] = p.get( i ); }
      if( k < 3 ) return null;
      Path2D path = new Path2D.Double();
      path.moveTo( h[0][0], h[0][1] );
      for( int i = 1; i < k - 1; i++ ) path.lineTo( h[i][0], h[i][1] );
      path.closePath();
      return path;
    }
    private double cross( double[] o, double[] a, double[] b ) { return ( a[0] - o[0] ) * ( b[1] - o[1] ) - ( a[1] - o[1] ) * ( b[0] - o[0] ); }
  }
}
