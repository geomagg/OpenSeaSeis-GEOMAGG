/* SeaView plugin: f-k spectrum and phase velocity vs period of the active pane (a VSG from Interferometria)
   M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugin;

import cseis.jni.csVirtualSeismicReader;
import cseis.seis.csHeader;
import cseis.seis.csHeaderDef;
import cseis.seis.csISeismicTraceBuffer;
import cseis.seis.csTraceBuffer;
import java.awt.GridBagLayout;
import java.util.Locale;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JTextField;

/** Dialog of csFKPeriodo: reads the parameters and the traces, computes both images and opens the window */
public class csPluginFKPeriodo implements csISeaViewPlugin {
  private static final String TITLE = "FK e velocidade x período";
  private String myOffHdr = "offset";
  private int mySide = csDispersionFC.SIDE_SUM;
  private double myTmin = 0.4, myTmax = 10.0, myCmin = 150, myCmax = 2500, myLagMax = 0, myDmin = 1, myDmax = 1.0e30, myKmax = 0;
  private boolean myBalance = true;

  @Override
  public String getName() {
    return "FK e velocidade x período (VSG)...";
  }
  @Override
  public String getDescription() {
    return "Espectro f-k e imagem velocidade de fase x período do VSG no painel ativo, usando o offset";
  }

  @Override
  public void run( csIPluginContext ctx ) {
    csTomo.saveDir( ctx );                     // the save dialogs open in the folder of this pane's file
    csISeismicTraceBuffer buf = ctx.getTraceBuffer();
    csHeaderDef[] defs = ctx.getHeaderDef();
    if( buf == null || buf.numTraces() < 2 || defs == null ) { error( ctx, "São necessários pelo menos 2 traços no painel ativo" ); return; }
    double dt = ctx.getSampleInt() / 1000.0;
    int ns = buf.numSamples();
    String[] names = new String[defs.length];
    for( int i = 0; i < defs.length; i++ ) names[i] = defs[i].name;
    if( ctx.getHeaderIndex( myOffHdr ) < 0 ) myOffHdr = ctx.getHeaderIndex( "offset" ) >= 0 ? "offset" : names[0];
    boolean summed = csPluginDispersao.isSummed( ctx );

    JComboBox<String> comboOff = new JComboBox<String>( names );
    comboOff.setSelectedItem( myOffHdr );
    comboOff.setMaximumRowCount( 20 );
    JTextField tLag0 = new JTextField( fmt( csPluginDispersao.lag0Ms( ctx ) / 1000.0 ), 7 );
    JTextField tLagMax = new JTextField( fmt( myLagMax ), 6 );
    JComboBox<String> comboSide = new JComboBox<String>( csDispersionFC.SIDES );
    comboSide.setSelectedIndex( mySide );
    comboSide.setEnabled( !summed );
    JTextField tTmin = new JTextField( fmt( myTmin ), 6 ), tTmax = new JTextField( fmt( myTmax ), 6 );
    JTextField tCmin = new JTextField( fmt( myCmin ), 6 ), tCmax = new JTextField( fmt( myCmax ), 6 );
    JTextField tDmin = new JTextField( fmt( myDmin ), 6 ), tDmax = new JTextField( myDmax >= 1e29 ? "" : fmt( myDmax ), 6 );
    JTextField tKmax = new JTextField( fmt( myKmax ), 6 );
    JCheckBox boxBal = new JCheckBox( "FK: igualar a amplitude dos traços (RMS)", myBalance );
    tLag0.setToolTipText( "Tempo (eixo vertical) do lag 0. É lido do título do VSG. Lados somados: 0" );
    tLagMax.setToolTipText( "Maior lag usado [s]. 0 = até o fim do traço" );
    comboSide.setToolTipText( "Lado usado na velocidade x período. O FK mostra sempre os dois: k > 0 = lags positivos, k < 0 = lags negativos" );
    tTmin.setToolTipText( "A mesma banda vale para o FK: f = 1/T" );
    tTmax.setToolTipText( "Períodos maiores que ~metade do lag máximo não têm resolução" );
    tKmax.setToolTipText( "Maior número de onda do FK [1/km]. 0 = Nyquist espacial, 1/(2 dx)" );
    tDmax.setToolTipText( "Vazio = sem limite" );

    JPanel p = new JPanel( new GridBagLayout() );
    int row = 0;
    row = csPluginDispersao.addRow( p, row, "Cabeçalho de distância", comboOff, new JLabel( " (valor absoluto)" ), null );
    if( ctx.getHeaderIndex( "offset" ) < 0 ) {
      row = csPluginDispersao.addRow( p, row, "", new JLabel( "<html><font color='#b00000'>Este painel não tem o cabeçalho 'offset'. Rode sobre um VSG com<br>"
          + "offset = distância à fonte virtual (opção da Interferometria).</font></html>" ), null, null );
    }
    row = csPluginDispersao.addRow( p, row, "Período [s]  mín", tTmin, new JLabel( " máx" ), tTmax );
    row = csPluginDispersao.addRow( p, row, "Velocidade [m/s]  mín", tCmin, new JLabel( " máx" ), tCmax );
    row = csPluginDispersao.addRow( p, row, "Offset [m]  mín", tDmin, new JLabel( " máx" ), tDmax );
    row = csPluginDispersao.addRow( p, row, "Lag 0 no tempo [s]", tLag0, new JLabel( " lag máx usado [s] (0 = todo)" ), tLagMax );
    row = csPluginDispersao.addRow( p, row, "Lado (velocidade x período)", comboSide, null, null );
    row = csPluginDispersao.addRow( p, row, "FK: k máx [1/km]", tKmax, new JLabel( " (0 = automático)" ), null );
    row = csPluginDispersao.addRow( p, row, "", boxBal, null, null );
    JButton btnHelp = new JButton( "Ajuda" );
    btnHelp.addActionListener( e -> csClockHelp.showFK( btnHelp ) );
    row = csPluginDispersao.addRow( p, row, "", btnHelp, null, null );
    if( JOptionPane.showConfirmDialog( ctx.getParentFrame(), p, TITLE + " - " + ctx.getTitle(), JOptionPane.OK_CANCEL_OPTION, JOptionPane.PLAIN_MESSAGE ) != JOptionPane.OK_OPTION ) return;

    double lag0;
    try {
      lag0 = csPluginDispersao.num( tLag0 );
      myLagMax = csPluginDispersao.num( tLagMax );
      myTmin = csPluginDispersao.num( tTmin ); myTmax = csPluginDispersao.num( tTmax );
      myCmin = csPluginDispersao.num( tCmin ); myCmax = csPluginDispersao.num( tCmax );
      myDmin = csPluginDispersao.num( tDmin );
      myDmax = tDmax.getText().trim().isEmpty() ? 1.0e30 : csPluginDispersao.num( tDmax );
      myKmax = csPluginDispersao.num( tKmax );
    }
    catch( NumberFormatException e ) { error( ctx, "Número inválido" ); return; }
    myOffHdr = (String)comboOff.getSelectedItem();
    mySide = comboSide.getSelectedIndex();
    myBalance = boxBal.isSelected();
    if( myTmin <= 0 || myTmax <= myTmin ) { error( ctx, "Períodos: 0 < mín < máx" ); return; }
    if( 1.0 / myTmax >= 0.5 / dt ) { error( ctx, String.format( Locale.US, "O período máximo deve ser maior que %.4g s (2 amostras)", 2 * dt ) ); return; }
    if( myCmin <= 0 || myCmax <= myCmin ) { error( ctx, "Velocidades: 0 < mín < máx" ); return; }

    csDispersionFC.Params prm = new csDispersionFC.Params();
    prm.lag0 = (int)Math.round( lag0 / dt );
    if( prm.lag0 < 0 || prm.lag0 >= ns ) { error( ctx, "Lag 0 fora do traço" ); return; }
    prm.oneSided = summed || prm.lag0 == 0;      // lag 0 on the first sample: there are no negative lags
    prm.side = mySide;
    prm.tmax = myLagMax;
    prm.fmin = 1.0 / myTmax; prm.fmax = 1.0 / myTmin;
    prm.cmin = myCmin; prm.cmax = myCmax;
    prm.dmin = myDmin; prm.dmax = myDmax;
    prm.zeroPad = 4;                             // smooth image at long periods, where few frequencies fall

    int ih = ctx.getHeaderIndex( myOffHdr ), ntr = buf.numTraces();
    float[][] tr = new float[ntr][];
    double[] offs = new double[ntr];
    for( int i = 0; i < ntr; i++ ) {
      tr[i] = buf.samples( i );
      offs[i] = buf.headerValues( i )[ih].doubleValue();
    }
    csDispersionFC.Image img;
    csFKPeriodo.FK fk;
    double kmax;
    try {
      img = csDispersionFC.compute( tr, offs, dt, prm );
      kmax = myKmax > 0 ? myKmax / 1000.0 : img.dx > 0 ? 0.5 / img.dx : prm.fmax / prm.cmin;
      fk = csFKPeriodo.fk( tr, offs, dt, prm, kmax, myBalance );
    }
    catch( IllegalArgumentException e ) { error( ctx, e.getMessage() ); return; }

    double tUsed = ( img.nLagSamples - 1 ) * dt;
    StringBuilder info = new StringBuilder( String.format( Locale.US, "<b>%s</b><br>%d traços, %s de %.0f a %.0f m (Δx típico %.0f m), lags até %.4g s; velocidade x período: %s",
        ctx.getTitle(), img.nUsed, myOffHdr, img.dmin, img.dmax, img.dx, tUsed, prm.oneSided ? "traço a partir do lag 0" : csDispersionFC.SIDES[prm.side] ) );
    double cTrunc = img.dmax / Math.max( tUsed, dt );
    if( cTrunc > myCmin ) info.append( String.format( Locale.US, "<br><font color='#b00000'>Atenção: com lags até %.4g s, ondas mais lentas que %.0f m/s não chegam ao offset %.0f m; reduza o offset máximo ou aumente o lag</font>", tUsed, cTrunc, img.dmax ) );
    if( myTmax > 0.5 * tUsed ) info.append( String.format( Locale.US, "<br><font color='#b00000'>Atenção: períodos maiores que ~%.3g s (metade do lag usado) têm pouca resolução</font>", 0.5 * tUsed ) );
    // Separar (window button): the same traces, split along the line; the new panes keep the headers.
    // Wavenumbers only up to the spatial Nyquist 1/(2 dx): a wider grid spreads every wave over its aliases,
    // which fall beyond the line (tested: 81% of a fast wave leaked into the slow part).
    final String title = ctx.getTitle();
    final float sampleInt = ctx.getSampleInt();
    final int domain = ctx.getVerticalDomain();
    final double kmaxSplit = img.dx > 0 ? 0.5 / img.dx : kmax;
    final double fminSplit = prm.fmin, fmaxSplit = prm.fmax;
    csFKPeriodo.Splitter splitter = ( line, taper, keep ) -> {
      csFKPeriodo.Split sp = csFKPeriodo.separate( tr, offs, dt, fminSplit, fmaxSplit, kmaxSplit, line, taper, 3 );
      String band = String.format( Locale.US, "%.3g-%.3g Hz", fminSplit, fmaxSplit );
      ourCounter++;
      StringBuilder opened = new StringBuilder();
      if( keep != csFKPeriodo.KEEP_GUIDED ) {
        open( ctx, buf, defs, sampleInt, domain, sp.slow, String.format( Locale.US, "Scholte%d %s (mutado acima da linha: %s, %s)", ourCounter, title, line.describe(), band ) );
        opened.append( "Scholte" ).append( ourCounter );
      }
      if( keep != csFKPeriodo.KEEP_SCHOLTE ) {
        open( ctx, buf, defs, sampleInt, domain, sp.fast, String.format( Locale.US, "Guiada%d %s (mutado abaixo da linha: %s, %s)", ourCounter, title, line.describe(), band ) );
        opened.append( opened.length() > 0 ? " e " : "" ).append( "Guiada" ).append( ourCounter );
      }
      double fAlias = Double.NaN;
      for( double fq = fminSplit; fq <= fmaxSplit; fq += ( fmaxSplit - fminSplit ) / 500 ) if( line.kAt( fq ) >= sp.kmax ) { fAlias = fq; break; }
      String msg = String.format( Locale.US, "Filtrado (%s): %d traços, %d números de onda até %.3g 1/km (Δk = %.3g 1/km). Aberto: %s.",
          line.describe(), sp.nUsed, sp.nk, sp.kmax * 1000, sp.dk * 1000, opened );
      if( !Double.isNaN( fAlias ) ) msg += String.format( Locale.US, " Atenção: acima de %.3g Hz a linha passa do Nyquist espacial (%.3g 1/km): ali tudo fica na onda guiada.", fAlias, sp.kmax * 1000 );
      return msg;
    };
    csFKPeriodo.Frame f = new csFKPeriodo.Frame( fk, img, myTmin, myTmax, ctx.getTitle(), info.toString(), splitter );
    f.setLocationRelativeTo( ctx.getParentFrame() );
    f.setVisible( true );
  }

  private static int ourCounter = 0;

  /** New pane with the traces `data` and the headers of `buf` */
  private static void open( csIPluginContext ctx, csISeismicTraceBuffer buf, csHeaderDef[] defs, float sampleInt, int domain, float[][] data, String title ) {
    csVirtualSeismicReader reader = new csVirtualSeismicReader( data[0].length, defs.length, sampleInt, defs, domain );
    csTraceBuffer out = reader.retrieveTraceBuffer();
    for( int i = 0; i < data.length; i++ ) {
      csHeader[] hin = buf.headerValues( i );
      csHeader[] hout = new csHeader[defs.length];
      for( int ih = 0; ih < defs.length; ih++ ) hout[ih] = ih < hin.length ? new csHeader( hin[ih] ) : new csHeader( 0 );
      out.addTrace( data[i], hout );
    }
    ctx.openNewPane( reader, title );
  }

  private static String fmt( double v ) { return csDispersionFC.fmt( v ); }
  private static void error( csIPluginContext ctx, String text ) {
    JOptionPane.showMessageDialog( ctx.getParentFrame(), text, TITLE, JOptionPane.ERROR_MESSAGE );
  }
}
