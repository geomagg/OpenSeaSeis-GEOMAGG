/* M. A. Gallotti Guimaraes (COPPE-UFRJ), 2026 */

package cseis.plugins;

import cseis.plugin.csPluginFKPeriodo;
import cseis.seaview.SeaView;
import cseis.seaview.plugin.csPluginContext;
import cseis.seaview.plugin.csSeaViewPlugin;

/**
 * Menu 'Plugins' entry: f-k spectrum and phase velocity vs period of the active pane (a VSG).
 * Registered in cseis/resources/seaview_plugins.txt. The dialog is in cseis.plugin.csPluginFKPeriodo.
 */
public class csSpkFKPeriodoPlugin implements csSeaViewPlugin {
  @Override
  public String getName() {
    return "FK e velocidade x periodo (VSG)";
  }
  @Override
  public void install( csPluginContext context ) {
    final SeaView seaview = context.getSeaView();
    final csPluginFKPeriodo tool = new csPluginFKPeriodo();
    context.addMenuItem( tool.getName(), () -> seaview.runPlugin( tool ) )
           .setToolTipText( tool.getDescription() );
  }
}
