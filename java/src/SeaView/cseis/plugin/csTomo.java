/* Tomography of ambient-noise Scholte waves: OBN lines, nodes and subarrays
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import cseis.jni.csNativeSeismicReader;
import cseis.seis.csHeader;
import java.awt.Color;
import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Data of the tomography: the OBN lines found in a folder of .cseis files (one trace per node), and the
 * subarrays (named sets of nodes) chosen by the user. A node is identified by line and receiver (rcv).
 * <p>Line number of a file: header linenum, else obn_id / 10000, else the digits after 'L' in the file name.
 * Receiver: header rcv, else obn_id % 10000, else the trace number. Coordinates: rec_x, rec_y.
 */
public final class csTomo {
  private csTomo() {}

  public static final class Node {
    public final int line, rcv, trace;
    public final double x, y;
    public final File file;
    Node( int line, int rcv, double x, double y, File file, int trace ) { this.line = line; this.rcv = rcv; this.x = x; this.y = y; this.file = file; this.trace = trace; }
    public long key() { return csTomo.key( line, rcv ); }
    public String label() { return "L" + line + " rcv " + rcv; }
  }
  public static long key( int line, int rcv ) { return (long)line * 1000000L + rcv; }

  public static final class Line {
    public final int line;
    public final File file;
    public final List<Node> nodes = new ArrayList<Node>();
    public String warning = "";
    Line( int line, File file ) { this.line = line; this.file = file; }
  }

  public static final class Subarray {
    public String name;
    public Color color;
    public final LinkedHashSet<Long> keys = new LinkedHashSet<Long>();
    public Subarray( String name, Color color ) { this.name = name; this.color = color; }
  }

  /** Colors of the subarrays, in order */
  public static final Color[] COLORS = {
    new Color( 31, 119, 180 ), new Color( 255, 127, 14 ), new Color( 44, 160, 44 ), new Color( 214, 39, 40 ),
    new Color( 148, 103, 189 ), new Color( 140, 86, 75 ), new Color( 227, 119, 194 ), new Color( 23, 190, 207 ),
    new Color( 188, 189, 34 ), new Color( 127, 127, 127 ) };

  public interface Progress { boolean step( int done, int total, String file ); }   // false = stop

  private static final Pattern LINE_IN_NAME = Pattern.compile( "(?i)(?:^|[^a-z])L(\\d{3,5})" );

  /** Lines of all .cseis files of a folder (not recursive), sorted by line number; warnings for repeated files/coordinates */
  public static List<Line> scanFolder( File dir, Progress prog, List<String> errors ) {
    File[] fs = dir.listFiles( f -> f.getName().toLowerCase( Locale.ROOT ).endsWith( ".cseis" ) && f.isFile() );
    if( fs == null ) fs = new File[0];
    Arrays.sort( fs );
    List<Line> out = new ArrayList<Line>();
    for( int i = 0; i < fs.length; i++ ) {
      if( prog != null && !prog.step( i, fs.length, fs[i].getName() ) ) break;
      try { out.add( scanFile( fs[i] ) ); }
      catch( Exception e ) { errors.add( fs[i].getName() + ": " + e.getMessage() ); }
    }
    out.sort( ( a, b ) -> a.line != b.line ? Integer.compare( a.line, b.line ) : a.file.getName().compareTo( b.file.getName() ) );
    markDuplicates( out );
    return out;
  }

  public static Line scanFile( File f ) throws Exception {
    csNativeSeismicReader r = new csNativeSeismicReader( f.getPath() );
    try {
      int n = r.numTraces(), nh = r.numHeaders();
      Map<String,Integer> ix = new HashMap<String,Integer>();
      for( int i = 0; i < nh; i++ ) ix.put( r.headerName( i ).toLowerCase( Locale.ROOT ), i );
      if( !ix.containsKey( "rec_x" ) || !ix.containsKey( "rec_y" ) ) throw new IOException( "sem os headers rec_x/rec_y" );
      double[] x = peek( r, "rec_x", n ), y = peek( r, "rec_y", n );
      double[] lin = ix.containsKey( "linenum" ) ? peek( r, "linenum", n ) : null;
      double[] oid = ix.containsKey( "obn_id" ) ? peek( r, "obn_id", n ) : null;
      double[] rcv = ix.containsKey( "rcv" ) ? peek( r, "rcv", n ) : null;
      int fromName = -1;
      Matcher m = LINE_IN_NAME.matcher( f.getName() );
      if( m.find() ) fromName = Integer.parseInt( m.group( 1 ) );
      Line L = null;
      for( int t = 0; t < n; t++ ) {
        int ln = lin != null && lin[t] > 0 ? (int)lin[t] : oid != null && oid[t] >= 10000 ? (int)( oid[t] / 10000 ) : fromName;
        if( ln < 0 ) throw new IOException( "linha desconhecida (sem linenum/obn_id e sem Lnnnn no nome)" );
        int rc = rcv != null && rcv[t] > 0 ? (int)rcv[t] : oid != null && oid[t] >= 10000 ? (int)( oid[t] % 10000 ) : t + 1;
        if( L == null ) L = new Line( ln, f );
        else if( ln != L.line ) L.warning = add( L.warning, "mais de uma linha no arquivo (usada a " + L.line + ")" );
        L.nodes.add( new Node( L.line, rc, x[t], y[t], f, t ) );
      }
      if( L == null ) throw new IOException( "arquivo sem traços" );
      L.nodes.sort( ( a, b ) -> Integer.compare( a.rcv, b.rcv ) );
      return L;
    }
    finally { r.closeFile(); }
  }
  private static double[] peek( csNativeSeismicReader r, String name, int n ) throws Exception {
    r.setHeaderToPeek( name );
    double[] v = new double[n];
    csHeader h = new csHeader();
    for( int t = 0; t < n; t++ ) v[t] = r.peekHeaderValue( t, h ) ? h.doubleValue() : Double.NaN;
    return v;
  }
  private static String add( String w, String s ) { return w.isEmpty() ? s : w + "; " + s; }

  /** Lines that are the same file (links) or have the same coordinates as another line */
  static void markDuplicates( List<Line> lines ) {
    Map<String,Line> byReal = new HashMap<String,Line>(), byCoords = new HashMap<String,Line>();
    Map<Integer,Integer> count = new TreeMap<Integer,Integer>();
    for( Line L : lines ) count.merge( L.line, 1, Integer::sum );
    for( Line L : lines ) {
      if( count.get( L.line ) > 1 ) L.warning = add( L.warning, "linha " + L.line + " em mais de um arquivo" );
      String real;
      try { real = L.file.toPath().toRealPath().toString(); } catch( IOException e ) { real = L.file.getAbsolutePath(); }
      Line o = byReal.putIfAbsent( real, L );
      if( o != null ) {
        // the line whose number does not match the target (e.g. WORK/L1981/data_matrix.cseis) is the wrong link
        String target = new File( real ).getParentFile().getName() + "/" + new File( real ).getName();
        boolean lIsWrong = !target.contains( String.valueOf( L.line ) ), oIsWrong = !target.contains( String.valueOf( o.line ) );
        if( lIsWrong == oIsWrong ) { L.warning = add( L.warning, "mesmo arquivo que L" + o.line ); o.warning = add( o.warning, "mesmo arquivo que L" + L.line ); }
        else {
          Line w = lIsWrong ? L : o, g = lIsWrong ? o : L;
          w.warning = add( w.warning, "é link para " + target + ": os dados são da L" + g.line );
          g.warning = add( g.warning, "o arquivo da L" + w.line + " aponta para este" );
        }
      }
      StringBuilder sb = new StringBuilder();
      for( Node nd : L.nodes ) sb.append( Math.round( nd.x ) ).append( ',' ).append( Math.round( nd.y ) ).append( ';' );
      Line c = byCoords.putIfAbsent( sb.toString(), L );
      if( c != null && o == null ) { L.warning = add( L.warning, "coordenadas iguais às da L" + c.line );
                                     c.warning = add( c.warning, "coordenadas iguais às da L" + L.line ); }
    }
  }

  /** Statistics of a set of nodes: number of lines, aperture (largest distance), median nearest-neighbour distance */
  public static double[] stats( List<Node> nodes ) {
    int n = nodes.size();
    if( n == 0 ) return new double[]{ 0, 0, 0 };
    LinkedHashSet<Integer> lines = new LinkedHashSet<Integer>();
    double ap = 0;
    double[] nn = new double[n];
    Arrays.fill( nn, Double.MAX_VALUE );
    for( int i = 0; i < n; i++ ) {
      Node a = nodes.get( i );
      lines.add( a.line );
      for( int j = i + 1; j < n; j++ ) {
        Node b = nodes.get( j );
        double d = Math.hypot( a.x - b.x, a.y - b.y );
        ap = Math.max( ap, d );
        nn[i] = Math.min( nn[i], d ); nn[j] = Math.min( nn[j], d );
      }
    }
    double med = 0;
    if( n > 1 ) { Arrays.sort( nn ); med = nn[n / 2]; }
    return new double[]{ lines.size(), ap, med };
  }

  //------------------------------------------------------------------
  // file of the subarrays (text, tab-separated)

  public static void save( File f, File dataDir, List<Subarray> subs, Map<Long,Node> nodes ) throws IOException {
    try( PrintWriter w = new PrintWriter( f, "UTF-8" ) ) {
      w.println( "# Tomografia (SeaView): subarranjos de OBNs" );
      w.println( "# subarranjo<TAB>nome<TAB>cor ; depois uma linha por node: linha<TAB>rcv<TAB>x<TAB>y<TAB>arquivo<TAB>traço (0 = primeiro)" );
      if( dataDir != null ) w.println( "pasta_dados\t" + dataDir.getAbsolutePath() );
      for( Subarray s : subs ) {
        w.println( String.format( "subarranjo\t%s\t#%02x%02x%02x", s.name.replace( '\t', ' ' ), s.color.getRed(), s.color.getGreen(), s.color.getBlue() ) );
        for( long k : s.keys ) {
          Node n = nodes.get( k );
          int line = (int)( k / 1000000L ), rcv = (int)( k % 1000000L );
          if( n == null ) w.println( line + "\t" + rcv );
          else w.println( String.format( Locale.US, "%d\t%d\t%.2f\t%.2f\t%s\t%d", line, rcv, n.x, n.y, n.file.getAbsolutePath(), n.trace ) );
        }
      }
    }
  }

  //------------------------------------------------------------------
  // folder layout: LINHAS/<ANO-DIA-HORA-MIN-SEG>/SUPERGATHER/<arranjo>/

  public static final String SUPER_DIR = "SUPERGATHER", SUB_FILE = "subarranjo.txt";
  private static final Pattern DATE_DIR = Pattern.compile( "\\d{4}-\\d{3}-\\d{2}-\\d{2}-\\d{2}" );
  private static final java.util.prefs.Preferences PREFS = java.util.prefs.Preferences.userNodeForPackage( csTomo.class );

  /** Lines folder of the new layout: LINHAS/&lt;ANO-DIA-HORA-MIN-SEG&gt; (start of the data, julian day) */
  public static boolean isDated( File dir ) { return dir != null && DATE_DIR.matcher( dir.getName() ).matches(); }
  /** Results folder of a lines folder: dated folder -&gt; &lt;folder&gt;/SUPERGATHER (every arranjo is a folder there with its
   *  node list, subarranjo.txt, and its whole inversion); other folders -&gt; &lt;folder&gt;/TOMO */
  public static File resultsDir( File dataDir ) { return new File( dataDir, isDated( dataDir ) ? SUPER_DIR : "TOMO" ); }
  /** SUPERGATHER/&lt;name&gt;/subarranjo.txt of a dated lines folder */
  public static File arranjoFile( File dataDir, String name ) { return new File( new File( resultsDir( dataDir ), safeName( name ) ), SUB_FILE ); }
  /** A subarray name as a folder name */
  public static String safeName( String s ) {
    String t = s.trim().replaceAll( "[^A-Za-z0-9._-]+", "_" );
    return t.isEmpty() ? "subarranjo" : t;
  }
  /** The arranjos of a dated lines folder: one per folder of SUPERGATHER with a subarranjo.txt (name = folder), sorted */
  public static List<Subarray> loadArranjos( File dataDir, List<String> errors ) {
    List<Subarray> out = new ArrayList<Subarray>();
    File[] ds = resultsDir( dataDir ).listFiles( File::isDirectory );
    if( ds == null ) return out;
    Arrays.sort( ds );
    for( File d : ds ) {
      File f = new File( d, SUB_FILE );
      if( !f.isFile() ) continue;
      try {
        Loaded L = load( f );
        if( L.subs.isEmpty() ) continue;
        Subarray s = L.subs.get( 0 );
        s.name = d.getName();
        out.add( s );
      }
      catch( IOException e ) { if( errors != null ) errors.add( f + ": " + e.getMessage() ); }
    }
    return out;
  }
  /** Writes SUPERGATHER/&lt;name&gt;/subarranjo.txt (folder created) */
  public static File saveArranjo( File dataDir, Subarray s, Map<Long,Node> nodes ) throws IOException {
    File f = arranjoFile( dataDir, s.name );
    f.getParentFile().mkdirs();
    save( f, dataDir, java.util.Collections.singletonList( s ), nodes );
    return f;
  }
  /** Size of a folder tree [bytes] */
  public static long treeSize( File d ) {
    long n = 0;
    File[] fs = d.listFiles();
    if( fs == null ) return d.isFile() ? d.length() : 0;
    for( File f : fs ) n += f.isDirectory() ? treeSize( f ) : f.length();
    return n;
  }
  /** Deletes a folder tree */
  public static void deleteTree( File d ) throws IOException {
    File[] fs = d.listFiles();
    if( fs != null ) for( File f : fs ) { if( f.isDirectory() && !Files.isSymbolicLink( f.toPath() ) ) deleteTree( f ); else Files.delete( f.toPath() ); }
    Files.delete( d.toPath() );
  }

  /**
   * Folder where the save dialogs of a plugin (f-k, f-c, inversion) open: the folder of the file of the active pane
   * (remembered), else the last such folder (a computed pane, e.g. the filtered Scholte, comes from it), else the
   * results folder last used by the SW Inversion windows; null when none exists.
   */
  public static File saveDir( csIPluginContext ctx ) {
    File f = ctx != null ? ctx.getFile() : null;
    if( f != null && f.getParentFile() != null ) {
      PREFS.put( "pluginDir", f.getParentFile().getAbsolutePath() );
      return f.getParentFile();
    }
    return saveDir();
  }
  /** The last folder noted by {@link #saveDir(csIPluginContext)}, else the SW Inversion results folder; null when none exists */
  public static File saveDir() {
    for( String k : new String[]{ "pluginDir", "tomoDir" } ) {
      String d = PREFS.get( k, "" );
      if( !d.isEmpty() && new File( d ).isDirectory() ) return new File( d );
    }
    return null;
  }

  /** Result of {@link #load}: data folder (may be null) and the subarrays */
  public static final class Loaded { public File dataDir; public final List<Subarray> subs = new ArrayList<Subarray>(); }

  public static Loaded load( File f ) throws IOException {
    Loaded L = new Loaded();
    Subarray cur = null;
    int ln = 0;
    try( BufferedReader r = Files.newBufferedReader( f.toPath(), StandardCharsets.UTF_8 ) ) {
      String s;
      while( ( s = r.readLine() ) != null ) {
        ln++;
        if( s.trim().isEmpty() || s.startsWith( "#" ) ) continue;
        String[] t = s.split( "\t" );
        if( t[0].equals( "pasta_dados" ) && t.length > 1 ) { L.dataDir = new File( t[1] ); continue; }
        if( t[0].equals( "subarranjo" ) ) {
          Color c = COLORS[L.subs.size() % COLORS.length];
          if( t.length > 2 ) try { c = Color.decode( t[2].trim() ); } catch( NumberFormatException e ) { /* default */ }
          cur = new Subarray( t.length > 1 ? t[1] : "S" + ( L.subs.size() + 1 ), c );
          L.subs.add( cur );
          continue;
        }
        if( cur == null || t.length < 2 ) throw new IOException( "linha " + ln + " não reconhecida: " + s );
        try { cur.keys.add( key( Integer.parseInt( t[0].trim() ), Integer.parseInt( t[1].trim() ) ) ); }
        catch( NumberFormatException e ) { throw new IOException( "linha " + ln + ": esperado 'linha<TAB>rcv': " + s ); }
      }
    }
    return L;
  }
}
