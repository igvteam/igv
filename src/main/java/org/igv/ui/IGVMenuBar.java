package org.igv.ui;

import org.igv.DirectoryManager;
import org.igv.Globals;
import org.igv.aws.S3LoadDialog;
import org.igv.batch.CommandExecutor;
import org.igv.circview.CircularViewUtilities;
import org.igv.circview.ui.CircularView;
import org.igv.encode.EncodeTrackChooserFactory;
import org.igv.feature.genome.ChromSizesUtils;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.lists.GeneListManagerUI;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.oauth.OAuthProvider;
import org.igv.oauth.OAuthUtils;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.tools.IgvToolsGui;
import org.igv.tools.motiffinder.MotifFinderPlugin;
import org.igv.track.AttributeManager;
import org.igv.track.CombinedDataSourceDialog;
import org.igv.track.Track;
import org.igv.ucsc.hub.Hub;
import org.igv.ucsc.hub.HubDescriptor;
import org.igv.ucsc.hub.HubMenuItem;
import org.igv.ucsc.hub.HubRegistry;
import org.igv.ucsc.hub.HubSelectionDialog;
import org.igv.ucsc.hub.RemoveHubsDialog;
import org.igv.ui.action.*;
import org.igv.ui.commandbar.RemoveGenomesDialog;
import org.igv.ui.panel.MainPanel;
import org.igv.ui.panel.ReorderPanelsDialog;
import org.igv.ui.util.*;
import org.igv.util.AmazonUtils;
import org.igv.util.BrowserLauncher;
import org.igv.util.GoogleUtils;
import org.igv.util.LongRunningTask;
import org.igv.util.blat.BlatClient;

import javax.swing.*;
import javax.swing.event.MenuEvent;
import javax.swing.event.MenuListener;
import javax.swing.plaf.basic.BasicBorders;
import java.awt.*;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.event.KeyEvent;
import java.io.*;
import java.net.URI;
import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import static org.igv.prefs.Constants.*;
import static org.igv.ui.UIConstants.*;

/**
 * Main menu bar at top of window. File / genomes / view / etc.
 * Singleton
 *
 * @author jrobinso
 * @date Apr 4, 2011
 */
public class IGVMenuBar extends JMenuBar {

    private static Logger log = LogManager.getLogger(IGVMenuBar.class);


    private static IGVMenuBar instance;
    private JMenuItem reorderMenuItem;

    private JMenu extrasMenu;
    private JMenu googleMenu;
    private JMenu awsMenu;
    private AutosaveMenu autosaveMenu;
    private JMenu viewMenu;
    private IGV igv;

    private JMenuItem reloadSessionItem;
    private JMenuItem recentFilesMenu;
    private JMenuItem editAnnotationsItem;
    private JMenu fileMenu;
    private JMenu tracksMenu;

    static IGVMenuBar createInstance(IGV igv) {
        if (instance != null) {
            if (igv == instance.igv) {
                return instance;
            }
            throw new IllegalStateException("Cannot create another IGVMenuBar, use getInstance");
        }
        UIUtilities.invokeAndWaitOnEventThread(() -> instance = new IGVMenuBar(igv));
        return instance;
    }

    /**
     * The reorder item acts on panels with the 2.X panel layout, otherwise on tracks.
     */
    public void updateReorderMenuItem() {
        if (reorderMenuItem != null) {
            reorderMenuItem.setText(MainPanel.isLegacyLayoutEnabled() ? "Reorder Panels..." : "Reorder Tracks...");
        }
    }

    public static IGVMenuBar getInstance() {
        return instance;
    }

    private IGVMenuBar(IGV igv) {
        this.igv = igv;
        setBorder(new BasicBorders.MenuBarBorder(Color.GRAY, Color.GRAY));
        setBorderPainted(true);

        for (AbstractButton menu : createMenus()) {
            add(menu);
        }

        //This is for Macs, so showing the about dialog
        //from the command bar does what we want.
        if (Globals.IS_MAC) {
            DesktopIntegration.setAboutHandler(this);
            DesktopIntegration.setQuitHandler();
        }

    }

    public void showAboutDialog() {
        (new AboutDialog(igv.getMainFrame(), true)).setVisible(true);
    }


    private List<AbstractButton> createMenus() {

        List<AbstractButton> menus = new ArrayList<>();

        fileMenu = new JMenu("File");
        menus.add(fileMenu);
        menus.add(createGenomesMenu());
        tracksMenu = new JMenu("Tracks");
        menus.add(tracksMenu);
        //menus.add(createSessionsMenu("Sessions"));
        menus.add(createViewMenu("View"));
        menus.add(createRegionsMenu("Regions"));
        menus.add(createToolsMenu("Tools"));
        extrasMenu = createExtrasMenu("Extras");
        menus.add(extrasMenu);

        updateTracksMenu(GenomeManager.getInstance().getCurrentGenome());

        // Create a placehold Google menu.  If not explicitly enabled it will remain invisible until triggered
        // by loading a protected Google resource.  The oAuth properties are loaded only if it is enabled.
        try {
            googleMenu = createGoogleMenu();
            boolean enabled = PreferencesManager.getPreferences().getAsBoolean(ENABLE_GOOGLE_MENU);
            enableGoogleMenu(enabled);
            menus.add(googleMenu);
        } catch (IOException e) {
            log.error("Error creating google menu: " + e.getMessage());
        }


        awsMenu = createAWSMenu();
        awsMenu.setVisible(false);
        menus.add(awsMenu);
        //detecting the provider is slow, do it in another thread.  The oAuth configuration, which can define an
        //AWS provider, is read first.
        LongRunningTask.submit(() -> {
            OAuthUtils.getInstance();
            updateAWSMenu();
        });

        menus.add(createHelpMenu());

        return menus;
    }

    public void updateAWSMenu() {
        UIUtilities.invokeOnEventThread(() -> awsMenu.setVisible(AmazonUtils.isAwsProviderPresent()));
    }

    /**
     * Generate the "tools" menu.
     * Legacy pattern -- at one times tools could be loaded dynamically as plug-ins
     */
    JMenu createToolsMenu(String name) {

        JMenu menuItems = new JMenu(name);

        // batch script
        MenuAction menuAction = new RunScriptMenuAction("Run Batch Script...", KeyEvent.VK_X, igv);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // igvtools
        menuAction = new MenuAction("Run igvtools...", null, KeyEvent.VK_T) {
            @Override
            public void actionPerformed(ActionEvent e) {
                IgvToolsGui.launch(false, GenomeManager.getInstance().getGenomeId());
            }
        };
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // Motif finder
        menuItems.add(MotifFinderPlugin.getMenuItem());

        // BLAT
        menuItems.add(createBlatMenuItem());

        // Combine data tracks
        JMenuItem combineDataItem = new JMenuItem("Combine Data Tracks...");
        combineDataItem.addActionListener(new ActionListener() {
            @Override
            public void actionPerformed(ActionEvent e) {
                CombinedDataSourceDialog dialog = new CombinedDataSourceDialog(igv.getMainFrame());
                dialog.setVisible(true);
            }
        });
        menuItems.add(combineDataItem);

        return menuItems;

    }

    public void enableExtrasMenu() {
        extrasMenu.setVisible(true);
    }


    JMenu updateFileMenu(Genome genome) {

        fileMenu.removeAll();

        // This is called for every genome change.  The recent sessions listener of the menu just cleared would
        // otherwise stay, and insert its items at the top -- its separator is no longer in the menu.
        for (MenuListener listener : fileMenu.getMenuListeners()) {
            fileMenu.removeMenuListener(listener);
        }

        MenuAction menuAction;

        // Session items

        menuAction = new OpenSessionMenuAction("Load Session from File...", KeyEvent.VK_O, igv);
        menuAction.setToolTipText(OPEN_SESSION_TOOLTIP);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_SESSION_FROM_URL, KeyEvent.VK_U, igv);
        menuAction.setToolTipText(UIConstants.OPEN_SESSION_TOOLTIP);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new SaveSessionMenuAction("Save Session...", KeyEvent.VK_V, igv);
        menuAction.setToolTipText(UIConstants.SAVE_SESSION_TOOLTIP);
        JMenuItem saveSessionItem = MenuAndToolbarUtils.createMenuItem(menuAction);
        fileMenu.add(saveSessionItem);

        fileMenu.add(new JSeparator());

        menuAction = new NewSessionMenuAction("New Session", -1, igv);
        menuAction.setToolTipText(NEW_SESSION_TOOLTIP);
        JMenuItem newSessionMenuItem = MenuAndToolbarUtils.createMenuItem(menuAction);
        fileMenu.add(newSessionMenuItem);


        reloadSessionItem = new JMenuItem("Reload Session");
        reloadSessionItem.setToolTipText(RELOAD_SESSION_TOOLTIP);
        reloadSessionItem.setEnabled(false);
        reloadSessionItem.addActionListener(e -> {
            String path = igv.getSession().getPath();
            if (path == null) {
                igv.newSessionInBackground();
            } else {
                LongRunningTask.submit(() -> igv.loadSession(path, null));
            }
        });
        fileMenu.add(reloadSessionItem);

        fileMenu.add(new JSeparator());

        autosaveMenu = new AutosaveMenu();
        fileMenu.add(autosaveMenu);

        JSeparator recentSessionsSep = new JSeparator();
        recentSessionsSep.setVisible(false);
        fileMenu.add(recentSessionsSep);
        fileMenu.add(new JSeparator());

        //Add dynamic list of recent sessions
        fileMenu.addMenuListener(new DynamicMenuItemsAdjustmentListener<>(
                fileMenu,
                recentSessionsSep,
                IGV.getInstance().getRecentSessionList(),
                session -> MenuAndToolbarUtils.createMenuItem(new OpenSessionMenuAction(session, IGV.getInstance())))
        );


        // Sample info Load menu items

        menuAction = new LoadFilesMenuAction("Load Sample Info from File...", KeyEvent.VK_L, igv, LoadFilesMenuAction.Type.SAMPLE_INFO);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));
        menuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_SAMPLEINFO_FROM_URL, KeyEvent.VK_U, igv);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));
        fileMenu.addSeparator();


        // Snapshot Application
        menuAction =
                new MenuAction("Save PNG Image ...", null, KeyEvent.VK_A) {
                    @Override
                    public void actionPerformed(ActionEvent e) {
                        igv.saveImage(igv.getMainPanel(), "png");

                    }
                };

        menuAction.setToolTipText(SAVE_PNG_IMAGE_TOOLTIP);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction =
                new MenuAction("Save SVG Image ...", null) {
                    @Override
                    public void actionPerformed(ActionEvent e) {
                        igv.saveImage(igv.getMainPanel(), "svg");

                    }
                };

        menuAction.setToolTipText(SAVE_SVG_IMAGE_TOOLTIP);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // TODO -- change "Exit" to "Close" for BioClipse
        fileMenu.add(new JSeparator());      // Exit
        menuAction =
                new MenuAction("Exit", null, KeyEvent.VK_X) {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        doExitApplication();
                    }
                };

        menuAction.setToolTipText(EXIT_TOOLTIP);
        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        return fileMenu;
    }

    JMenu createSessionsMenu(String name) {

        final JMenu menu = new JMenu(name);

        MenuAction menuAction;

        menuAction = new OpenSessionMenuAction("Load Session from File...", KeyEvent.VK_O, igv);
        menuAction.setToolTipText(OPEN_SESSION_TOOLTIP);
        menu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_SESSION_FROM_URL, KeyEvent.VK_U, igv);
        menuAction.setToolTipText(UIConstants.OPEN_SESSION_TOOLTIP);
        menu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new SaveSessionMenuAction("Save Session...", KeyEvent.VK_V, igv);
        menuAction.setToolTipText(UIConstants.SAVE_SESSION_TOOLTIP);
        JMenuItem saveSessionItem = MenuAndToolbarUtils.createMenuItem(menuAction);
        menu.add(saveSessionItem);

        menu.add(new JSeparator());

        menuAction = new NewSessionMenuAction("New Session", -1, igv);
        menuAction.setToolTipText(NEW_SESSION_TOOLTIP);
        JMenuItem newSessionMenuItem = MenuAndToolbarUtils.createMenuItem(menuAction);
        menu.add(newSessionMenuItem);


        reloadSessionItem = new JMenuItem("Reload Session");
        reloadSessionItem.setToolTipText(RELOAD_SESSION_TOOLTIP);
        reloadSessionItem.setEnabled(false);
        reloadSessionItem.addActionListener(e -> {
            String path = igv.getSession().getPath();
            if (path == null) {
                igv.newSessionInBackground();
            } else {
                LongRunningTask.submit(() -> igv.loadSession(path, null));
            }
        });
        menu.add(reloadSessionItem);

        menu.add(new JSeparator());

        autosaveMenu = new AutosaveMenu();
        menu.add(autosaveMenu);

        JSeparator recentSessionsSep = new JSeparator();
        recentSessionsSep.setVisible(false);
        menu.add(recentSessionsSep);
        menu.add(new JSeparator());

        //Add dynamic list of recent sessions
        menu.addMenuListener(new DynamicMenuItemsAdjustmentListener<>(
                menu,
                recentSessionsSep,
                IGV.getInstance().getRecentSessionList(),
                session -> MenuAndToolbarUtils.createMenuItem(new OpenSessionMenuAction(session, IGV.getInstance())))
        );

        return menu;
    }

    private JMenu createGenomesMenu() {

        JMenu menu = new JMenu("Genomes");

        // Hosted & Genark
        MenuAction genArkAction = new GenomeSelectionAction("Load Genome from Host ...", 0, igv);
        menu.add(MenuAndToolbarUtils.createMenuItem(genArkAction));

        // Load genome json file
        JMenuItem fileItem = new JMenuItem("Load Genome from File...", KeyEvent.VK_I);
        fileItem.addActionListener(e -> {
            try {
                File importDirectory = PreferencesManager.getPreferences().getLastGenomeImportDirectory();
                if (importDirectory == null) {
                    PreferencesManager.getPreferences().setLastGenomeImportDirectory(DirectoryManager.getUserDefaultDirectory());
                }
                // Display the dialog
                File file = FileDialogUtils.chooseFile("Load Genome", importDirectory, FileDialog.LOAD);

                // If a file selection was made, load it off the event thread
                if (file != null) {
                    // Disabled at once, so nothing else can be started; the genome load enables them again
                    setAllMenusEnabled(false);
                    LongRunningTask.submit(() -> {
                        try {
                            GenomeManager.getInstance().loadGenome(file.getAbsolutePath());
                        } catch (Exception ex) {
                            MessageUtils.showErrorMessage(ex.getMessage(), ex);
                        }
                    });
                }
            } catch (Exception ex) {
                MessageUtils.showErrorMessage(ex.getMessage(), ex);
            }
        });

        fileItem.setToolTipText("Load a FASTA, .json, or .genome file...");
        menu.add(fileItem);

        // Load genome from URL
        MenuAction urlMenuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_GENOME_FROM_URL, 0, igv);
        urlMenuAction.setToolTipText("Load a FASTA, .json, or .genome file...");
        menu.add(MenuAndToolbarUtils.createMenuItem(urlMenuAction));

        Genome currentGenome = GenomeManager.getInstance().getCurrentGenome();

        menu.add(new JSeparator());
        editAnnotationsItem = new JMenuItem("Select Default Annotations ...", KeyEvent.VK_E);
        editAnnotationsItem.addActionListener(e -> {
            try {
                GenomeManager.getInstance().updateAnnotations();
            } catch (IOException ex) {
                log.error("Error updating annotations", ex);
            }
        });
        editAnnotationsItem.setEnabled(currentGenome != null && currentGenome.getGenomeHub() != null);
        menu.add(editAnnotationsItem);

        menu.add(new JSeparator());

        // Add genome to combo box from server
        MenuAction menuAction = new MenuAction("Remove Genomes...", null) {
            @Override
            public void actionPerformed(ActionEvent event) {
                RemoveGenomesDialog dialog2 = new RemoveGenomesDialog(igv.getMainFrame());
                dialog2.setVisible(true);
            }
        };
        menuAction.setToolTipText("Remove genomes which appear in the dropdown list");
        menu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        return menu;
    }


    private JMenu createViewMenu(String name) {

        List<JComponent> menuItems = new ArrayList<JComponent>();
        MenuAction menuAction = null;

        // Preferences
        menuAction =
                new MenuAction("Preferences...", null, KeyEvent.VK_P) {
                    @Override
                    public void actionPerformed(ActionEvent e) {
                        UIUtilities.invokeOnEventThread(new Runnable() {
                            public void run() {
                                igv.doViewPreferences();
                            }
                        });
                    }
                };
        menuAction.setToolTipText(PREFERENCE_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // Show/hide track selection checkboxes
        menuItems.add(new JSeparator());
        JCheckBoxMenuItem selectTracksItem = new JCheckBoxMenuItem("Show Selection Checkboxes");
        selectTracksItem.setSelected(PreferencesManager.getPreferences().getAsBoolean(SHOW_SELECTION_PANEL));
        selectTracksItem.addActionListener(e -> {
            igv.getMainPanel().setSelectionPanelsVisible(selectTracksItem.isSelected());
        });
        menuItems.add(selectTracksItem);

        menuItems.add(new JSeparator());
        menuAction = new MenuAction("Show Name Panel", null, KeyEvent.VK_A) {
            @Override
            public void actionPerformed(ActionEvent e) {

                JCheckBoxMenuItem menuItem = (JCheckBoxMenuItem) e.getSource();
                if (menuItem.isSelected()) {
                    igv.getMainPanel().expandNamePanel();
                } else {
                    igv.getMainPanel().collapseNamePanel();
                }
            }
        };
        boolean isShowing = igv.getMainPanel().isExpanded();
        JCheckBoxMenuItem menuItem = new JCheckBoxMenuItem();
        menuItem.setSelected(isShowing);
        menuItem.setAction(menuAction);
        menuItems.add(menuItem);

        JMenuItem panelWidthmenuItem = new JMenuItem();
        menuAction = new MenuAction("Set Name Panel Width...", null, KeyEvent.VK_A) {
            @Override
            public void actionPerformed(ActionEvent e) {
                MainPanel mainPanel = igv.getMainPanel();
                String currentValue = String.valueOf(mainPanel.getNamePanelWidth());
                String newValue = MessageUtils.showInputDialog("Enter track name panel width: ", currentValue);
                if (newValue != null) {
                    try {
                        Integer w = Integer.parseInt(newValue);
                        if (w <= 0) throw new NumberFormatException();
                        PreferencesManager.getPreferences().put(NAME_PANEL_WIDTH, newValue);
                        mainPanel.setNamePanelWidth(w);
                    } catch (NumberFormatException ex) {
                        MessageUtils.showErrorMessage("Error: value must be a positive integer.", ex);
                    }
                }
            }
        };
        panelWidthmenuItem.setAction(menuAction);
        menuItems.add(panelWidthmenuItem);

        // Hide or Show the attribute panels
        //boolean isShow = PreferencesManager.getPreferences().getAsBoolean(SHOW_ATTRIBUTE_VIEWS_KEY);
        //igv.doShowAttributeDisplay(isShow);

        menuAction = new MenuAction("Show Attribute Display", null, KeyEvent.VK_A) {
            @Override
            public void actionPerformed(ActionEvent e) {

                JCheckBoxMenuItem menuItem = (JCheckBoxMenuItem) e.getSource();
                PreferencesManager.getPreferences().setShowAttributeView(menuItem.getState());
                igv.revalidateTrackPanels();
            }
        };
        boolean isShow = PreferencesManager.getPreferences().getAsBoolean(SHOW_ATTRIBUTE_VIEWS_KEY);
        menuItem = MenuAndToolbarUtils.createMenuItem(menuAction, isShow);
        menuItems.add(menuItem);


        menuAction =
                new MenuAction("Select Attributes to Show...", null, KeyEvent.VK_S) {
                    @Override
                    public void actionPerformed(ActionEvent e) {
                        igv.doSelectDisplayableAttribute();
                    }
                };
        menuAction.setToolTipText(SELECT_DISPLAYABLE_ATTRIBUTES_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new MenuAction("Show Header Panel", null, KeyEvent.VK_A) {
            @Override
            public void actionPerformed(ActionEvent e) {

                JCheckBoxMenuItem menuItem = (JCheckBoxMenuItem) e.getSource();
                if (menuItem.isSelected()) {
                    igv.getMainPanel().restoreHeader();
                } else {
                    igv.getMainPanel().removeHeader();
                }
                igv.getMainPanel().revalidateTrackPanels();
            }
        };
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction, true));

        menuAction =
                new MenuAction(MainPanel.isLegacyLayoutEnabled() ? "Reorder Panels..." : "Reorder Tracks...", null, KeyEvent.VK_S) {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        ReorderPanelsDialog dlg = new ReorderPanelsDialog(igv.getMainFrame());
                        dlg.setVisible(true);
                    }
                };
        reorderMenuItem = MenuAndToolbarUtils.createMenuItem(menuAction);
        menuItems.add(reorderMenuItem);

        JMenuItem newPanelItem = new JMenuItem("Add New Panel");
        newPanelItem.addActionListener(e -> {
            if (igv.getMainPanel().isLegacyLayout()) {
                igv.getMainPanel().addNewPanel();
            } else {
                MessageUtils.showMessage("Panels are available with the IGV 2.x layout.  To use it select the IGV 2.x " +
                        "layout under \"Track Layout\" in Preferences > Tracks.");
            }
        });
        menuItems.add(newPanelItem);

        menuItems.add(new JSeparator());
        JMenuItem circViewItem = new JMenuItem("Show circular view");
        circViewItem.addActionListener(e -> {
                    UIUtilities.invokeOnEventThread(() -> {
                        CircularViewUtilities.open();
                    });
                });
        menuItems.add(circViewItem);

        menuItems.add(new JSeparator());
        menuItems.add(new HistoryMenu("Go to"));


        // Add to IGVPanel menu
        MenuAction dataMenuAction = new MenuAction(name, null, KeyEvent.VK_V);
        viewMenu = MenuAndToolbarUtils.createMenu(menuItems, dataMenuAction);

        // Keep the "Show Selection Checkboxes" item in sync with state that can also be
        // changed by a single click in the track name panel.
        viewMenu.addMenuListener(new MenuListener() {
            @Override
            public void menuSelected(MenuEvent e) {
                selectTracksItem.setSelected(PreferencesManager.getPreferences().getAsBoolean(SHOW_SELECTION_PANEL));
            }

            @Override
            public void menuDeselected(MenuEvent e) {
            }

            @Override
            public void menuCanceled(MenuEvent e) {
            }
        });

        return viewMenu;
    }

    private JMenu createRegionsMenu(String name) {

        List<JComponent> menuItems = new ArrayList<JComponent>();
        MenuAction menuAction = null;


        menuAction = new NavigateRegionsMenuAction("Region Navigator ...", IGV.getInstance());
        menuAction.setToolTipText(UIConstants.REGION_NAVIGATOR_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction =
                new MenuAction("Gene Lists...", null, KeyEvent.VK_S) {
                    @Override
                    public void actionPerformed(ActionEvent e) {
                        (GeneListManagerUI.getInstance(igv.getMainFrame())).setVisible(true);
                    }
                };
        menuAction.setToolTipText("Open gene list manager");
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuItems.add(new JSeparator());

        // Export Regions
        menuAction = new ExportRegionsMenuAction("Export Regions ...", KeyEvent.VK_E, IGV.getInstance());
        menuAction.setToolTipText(UIConstants.EXPORT_REGION_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));


        // Import Regions
        menuAction = new ImportRegionsMenuAction("Import Regions ...", KeyEvent.VK_I, IGV.getInstance());
        menuAction.setToolTipText(IMPORT_REGION_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        MenuAction dataMenuAction = new MenuAction(name, null, KeyEvent.VK_V);
        JMenu regionMenu = MenuAndToolbarUtils.createMenu(menuItems, dataMenuAction);
        return regionMenu;
    }

    /**
     * Update the Tracks menu.  The items presented depend on the current genome.
     *
     * @param genome
     */
    private void updateTracksMenu(Genome genome) {

        if (genome == null) {
            return;
        }

        tracksMenu.removeAll();

        MenuAction menuAction = null;

        // Load menu items
        menuAction = new LoadFilesMenuAction("Load Tracks from File...", KeyEvent.VK_L, igv);
        menuAction.setToolTipText(UIConstants.LOAD_TRACKS_TOOLTIP);
        tracksMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_TRACKS_FROM_URL, KeyEvent.VK_U, igv);
        menuAction.setToolTipText(UIConstants.LOAD_TRACKS_TOOLTIP);
        tracksMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // Genome defined hubs -- these are curated, typically a single hub for annotations.
        if (genome.getTrackHubs().size() > 0 || !genome.getFailedTrackHubs().isEmpty()) {
            tracksMenu.addSeparator();
            for (Hub trackHub : genome.getTrackHubs()) {
                tracksMenu.add(createTrackHubItem(trackHub.getDescriptor(), genome.getUCSCId()));
            }


            // Genome defined hubs that could not be loaded.  Shown disabled, rather than omitted, so it is clear that a
            // hub is missing.  The reason is in the log.
            for (String failedHubUrl : genome.getFailedTrackHubs()) {
                JMenuItem failedItem = new JMenuItem(failedHubUrl + " (failed to load)");
                failedItem.setEnabled(false);
                tracksMenu.add(failedItem);
            }
        }

//        fileMenu.add(new JSeparator());
//        menuAction = new ReloadTracksMenuAction("Reload Tracks", -1, igv);
//        menuAction.setToolTipText(RELOAD_SESSION_TOOLTIP);
//        fileMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // The legacy "load from server" menu.  Most IGV users will never see it, but some might have custom settings that use it
        if (genome != null && LoadFromServerAction.getNodeURLs(genome.getId()) != null && !LoadFromServerAction.getNodeURLs(genome.getId()).isEmpty()) {
            menuAction = new LoadFromServerAction("Load Tracks from Server...", KeyEvent.VK_S, igv);
            menuAction.setToolTipText(UIConstants.LOAD_SERVER_DATA_TOOLTIP);
            JMenuItem loadTracksFromServerMenuItem = MenuAndToolbarUtils.createMenuItem(menuAction);
            tracksMenu.add(loadTracksFromServerMenuItem);
            tracksMenu.addSeparator();
        }



        // ENCODE items.  These will be hidden / shown depending on genome chosen
        String ucscId = genome.getUCSCId();
        if (EncodeTrackChooserFactory.genomeSupportedUCSC(ucscId) || EncodeTrackChooserFactory.genomeSupported(ucscId)) {

            // ENCODE DCC hosted menu. These are the "new" ENCODE tracks, hosted on DCC servers, not UCSC.
            if (EncodeTrackChooserFactory.genomeSupported(ucscId)) {
                JMenuItem chipItem = new JMenuItem();
                chipItem.setAction(new BrowseEncodeAction("ENCODE ChIP Signals ...", 0, BrowseEncodeAction.Type.SIGNALS_CHIP, igv));
                tracksMenu.add(chipItem);

                JMenuItem otherSignalsItem = new JMenuItem();
                otherSignalsItem.setAction(new BrowseEncodeAction("ENCODE Other Signals ...", 0, BrowseEncodeAction.Type.SIGNALS_OTHER, igv));
                tracksMenu.add(otherSignalsItem);

                if (EncodeTrackChooserFactory.hicSupportedUCSC(ucscId)) {
                    JMenuItem hicSignalsItem = new JMenuItem();
                    hicSignalsItem.setAction(new BrowseEncodeAction("ENCODE Contact Maps ...", 0, BrowseEncodeAction.Type.HIC, igv));
                    tracksMenu.add(hicSignalsItem);
                }

                JMenuItem otherItem = new JMenuItem();
                otherItem.setAction(new BrowseEncodeAction("ENCODE Other ...", 0, BrowseEncodeAction.Type.OTHER, igv));
                tracksMenu.add(otherItem);
            }

            // UCSC hosted ENCODE menu (2012).
            if (EncodeTrackChooserFactory.genomeSupportedUCSC(ucscId)) {
                JMenuItem encodeUCSCMenuItem = MenuAndToolbarUtils.createMenuItem(
                        new BrowseEncodeAction("ENCODE 2012 UCSC Repository ...", KeyEvent.VK_E, BrowseEncodeAction.Type.UCSC, igv));
                tracksMenu.add(encodeUCSCMenuItem);
            }

            if ("hg38".equals(ucscId)) {
                JMenuItem fdnItem = new JMenuItem();
                fdnItem.setAction(new BrowseEncodeAction("4DN ...", 0, BrowseEncodeAction.Type.FOUR_DN, igv));
                tracksMenu.add(fdnItem);
            }

        }

        // Hubs
        // User selected UCSC public and user loaded hubs.  Selections are stored in "hubs.txt" file.  A hub that
        // is also one of the genome's own hubs (e.g. the hub an assembly was created from) is listed once, above.
        Set<String> genomeHubUrls = genome.getTrackHubs().stream().map(Hub::getUrl).collect(Collectors.toSet());
        List<HubDescriptor> selectedHubs = HubRegistry.getSelectedHubsForGenome(genome.getUCSCId()).stream()
                .filter(hd -> !HubRegistry.containsHub(genomeHubUrls, hd.getUrl()))
                .collect(Collectors.toList());

        // Add separator if there are any hubs
        if(selectedHubs != null && selectedHubs.size() > 0) {
            tracksMenu.addSeparator();
            // Pad the heading so its text lines up with the menu item text (item margin + icon column)
            JLabel hubsHeading = new JLabel("Hubs", JLabel.LEFT);
            hubsHeading.setFont(FontManager.getFont(Font.BOLD, 12));
            Insets itemInsets = new JMenuItem().getInsets();
            Dimension iconSize = UIManager.getDimension("MenuItem.minimumIconSize");
            int iconColumn = iconSize == null ? 0 : iconSize.width + new JMenuItem().getIconTextGap();
            hubsHeading.setBorder(BorderFactory.createEmptyBorder(itemInsets.top, itemInsets.left + iconColumn, itemInsets.bottom, itemInsets.right));
            tracksMenu.add(hubsHeading);

            for (HubDescriptor hub : selectedHubs) {
                tracksMenu.add(createTrackHubItem(hub, genome.getUCSCId()));
            }
        }

        // Hub management.  "Select Public Track Hub" chooses from the UCSC registry, "Add Track Hub from URL" adds any hub;
        // both load the hub the same way.  "Remove Hubs" drops hubs from either source.
        tracksMenu.addSeparator();

        // Both items are always present; an item that comes and goes is confusing.  An empty list is reported
        // when the item is used.
        JMenuItem selectHubItem = new JMenuItem("Select Public Track Hub ...");
        selectHubItem.addActionListener(e -> {
            // The public list is fetched on first use, off the event thread
            LongRunningTask.submit(() -> {
                final List<HubDescriptor> publicHubs = HubRegistry.getUcscPublicHubDescriptors();
                UIUtilities.invokeOnEventThread(() -> {
                    if (publicHubs.isEmpty()) {
                        MessageUtils.showMessage("The UCSC public hub list could not be loaded.");
                        return;
                    }
                    final HubSelectionDialog hubSelectionDialog = new HubSelectionDialog(igv.getMainFrame());
                    hubSelectionDialog.setVisible(true);
                    HubDescriptor selected = hubSelectionDialog.getSelectedHub();
                    if (selected != null) {
                        LoadFromURLMenuAction.loadTrackHub(selected.getUrl(), true);
                    }
                });
            });
        });
        tracksMenu.add(selectHubItem);

        // Load hub from URL
        menuAction = new LoadFromURLMenuAction(LoadFromURLMenuAction.LOAD_HUB_FROM_URL, KeyEvent.VK_H, igv);
        tracksMenu.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        JMenuItem removeHubsItem = new JMenuItem("Remove Hubs ...");
        removeHubsItem.addActionListener(e -> {
            if (HubRegistry.getSelectedHubs().isEmpty()) {
                MessageUtils.showMessage("<html>No hubs to remove.<br><br>Hubs selected from the public list or added " +
                        "by URL are removed here.  A hub that defines a genome's assembly is part of that genome " +
                        "and is removed with it (Genomes > Remove Genomes...).");
                return;
            }
            final RemoveHubsDialog removeHubsDialog = new RemoveHubsDialog(igv.getMainFrame());
            removeHubsDialog.setVisible(true);
            List<HubDescriptor> removed = removeHubsDialog.getHubsToRemove();
            if (!removed.isEmpty()) {
                Set<String> removedUrls = removed.stream().map(HubDescriptor::getUrl).collect(Collectors.toSet());
                HubRegistry.setSelectedHubs(HubRegistry.getSelectedHubs().stream()
                        .filter(hd -> !removedUrls.contains(hd.getUrl()))
                        .collect(Collectors.toList()));
                updateTracksMenu(GenomeManager.getInstance().getCurrentGenome());
            }
        });
        tracksMenu.add(removeHubsItem);

    }

    private JMenu createHelpMenu() {

        List<JComponent> menuItems = new ArrayList<JComponent>();

        MenuAction menuAction = null;

        menuAction =
                new MenuAction("User Guide ... ") {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        try {
                            BrowserLauncher.openURL(SERVER_BASE_URL + "igv/UserGuide");
                        } catch (IOException ex) {
                            log.error("Error opening browser", ex);
                        }

                    }
                };
        menuAction.setToolTipText(HELP_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));


        if (Desktop.isDesktopSupported()) {
            final Desktop desktop = Desktop.getDesktop();
            if (desktop.isSupported(Desktop.Action.MAIL)) {

                menuAction =
                        new MenuAction("Help Forum...") {

                            @Override
                            public void actionPerformed(ActionEvent e) {
                                try {
                                    URI uri = new URI("http://groups.google.com/forum/#!forum/igv-help");
                                    Desktop.getDesktop().browse(uri);
                                } catch (Exception ex) {
                                    log.error("Error opening igv-help uri", ex);
                                }

                            }
                        };
                menuAction.setToolTipText("Email support");
                menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));
            }
        }

        menuAction =
                new MenuAction("About IGV ") {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        (new AboutDialog(igv.getMainFrame(), true)).setVisible(true);
                    }
                };
        menuAction.setToolTipText(ABOUT_TOOLTIP);
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        MenuAction helpMenuAction = new MenuAction("Help");


        return MenuAndToolbarUtils.createMenu(menuItems, helpMenuAction);
    }

    private JMenu createExtrasMenu(String name) {

        List<JComponent> menuItems = new ArrayList<JComponent>();

        JMenuItem memTest = new JMenuItem("Memory test");
        memTest.addActionListener(e -> {
            try {
                CommandExecutor exe = new CommandExecutor(this.igv);
                int count = 1;
                int start = 0;
                exe.execute("snapshotDirectory /Users/jrobinso/Downloads/tmp");
                while (count++ < 10000) {
                    exe.execute("goto chr1:" + start + "-" + (start + 1000));
                    exe.execute("snapshot");
                    start += 1000;
                }
            } catch (IOException ex) {
                log.error("Error executing command", ex);
            }
        });
        menuItems.add(memTest);

        MenuAction menuAction = null;

        // Preferences reset
        menuAction = new ResetPreferencesAction("Reset Preferences", IGV.getInstance());
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));
        menuItems.add(new JSeparator());


        // Set frame dimensions
        menuAction =
                new MenuAction("Set window dimensions", null, KeyEvent.VK_C) {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        String value = JOptionPane.showInputDialog("Enter dimensions, e.g. 800x400");
                        if (value != null) {
                            String[] vals = value.split("x");
                            if (vals.length == 2) {
                                int w = Integer.parseInt(vals[0]);
                                int h = Integer.parseInt(vals[1]);
                                igv.getMainFrame().setSize(w, h);
                            }
                        }
                    }
                };
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        // Save entire window
        menuAction =
                new MenuAction("Save PNG Screenshot ...", null, KeyEvent.VK_A) {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        igv.saveImage(igv.getContentPane(), "png");

                    }
                };

        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));

        menuAction =
                new MenuAction("Save SVG Screenshot ...", null) {

                    @Override
                    public void actionPerformed(ActionEvent e) {
                        igv.saveImage(igv.getContentPane(), "svg");

                    }
                };

        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));


        menuAction = new ExportTrackNamesMenuAction("Export track names...", IGV.getInstance());
        menuItems.add(MenuAndToolbarUtils.createMenuItem(menuAction));


        MenuAction extrasMenuAction = new MenuAction(name);
        JMenu menu = MenuAndToolbarUtils.createMenu(menuItems, extrasMenuAction);


        //
        JMenu lfMenu = new JMenu("L&F");
        LookAndFeel lf = UIManager.getLookAndFeel();
        for (UIManager.LookAndFeelInfo info : UIManager.getInstalledLookAndFeels()) {

            final String lfName = info.getName();
            JMenuItem cb = new JMenuItem(lfName);
            //cb.setSelected(info.getClassName().equals(lf.getClass().getName());
            cb.addActionListener(new AbstractAction() {

                public void actionPerformed(ActionEvent actionEvent) {
                    for (UIManager.LookAndFeelInfo info : UIManager.getInstalledLookAndFeels()) {

                        if (lfName.equals(info.getName())) {
                            try {
                                UIManager.setLookAndFeel(info.getClassName());
                            } catch (Exception e) {
                                e.printStackTrace();
                            }
                            break;
                        }
                    }
                }
            });
            lfMenu.add(cb);
        }
        menu.add(lfMenu);

        JMenuItem updateCS = new JMenuItem("Update chrom sizes");
        updateCS.addActionListener(e -> {
            try {
                ChromSizesUtils.main(new String[]{});
            } catch (IOException ioException) {
                ioException.printStackTrace();
            }
        });
        menu.add(updateCS);

        menu.setVisible(false);
        return menu;
    }

    private JMenu createAWSMenu() {

        boolean usingCognito = AmazonUtils.GetCognitoConfig() != null;

        JMenu menu = new JMenu("Amazon");

        // Login
        final JMenuItem login = new JMenuItem("Login");
        login.addActionListener(e -> {
            try {
                OAuthProvider oauth = OAuthUtils.getInstance().getAWSProvider();
                oauth.openAuthorizationPage();
            } catch (Exception ex) {
                MessageUtils.showErrorMessage("Error fetching oAuth tokens.  See log for details", ex);
                log.error("Error fetching oAuth tokens", ex);
            }
        });
        login.setEnabled(usingCognito);
        login.setVisible(usingCognito);
        menu.add(login);

        // Logout
        final JMenuItem logout = new JMenuItem("Logout");
        logout.addActionListener(e -> {
            OAuthProvider oauth = OAuthUtils.getInstance().getAWSProvider();
            oauth.logout();
        });
        logout.setEnabled(false);
        logout.setVisible(usingCognito);
        menu.add(logout);

        // Load item, added to menu later
        final JMenuItem loadS3 = new JMenuItem("Load from S3 bucket");
        loadS3.addActionListener(e -> {
            List<String> buckets = AmazonUtils.ListBucketsForUser();
            log.debug(buckets);

            UIUtilities.invokeOnEventThread(() -> {
                S3LoadDialog dlg = new S3LoadDialog(igv.getMainFrame());
                dlg.setModal(true);
                dlg.setVisible(true);
                dlg.dispose();
            });
        });
        loadS3.setEnabled(!usingCognito);  // If using Cognito, disalbe initially
        menu.add(loadS3);

        menu.addMenuListener(new MenuSelectedListener() {
            @Override
            public void menuSelected(MenuEvent e) {
                if (AmazonUtils.GetCognitoConfig() != null) {
                    Runnable runnable = () -> {
                        OAuthProvider oauth = OAuthUtils.getInstance().getAWSProvider();
                        boolean loggedIn = oauth.isLoggedIn();
                        log.debug("MenuBar is user loggedIn?: " + loggedIn);

                        if (loggedIn) {
                            login.setText(oauth.getCurrentUserName());
                        } else {
                            login.setText("Login ...");
                        }
                        login.setVisible(true);
                        logout.setVisible(true);
                        login.setEnabled(!loggedIn);
                        logout.setEnabled(loggedIn);
                        loadS3.setEnabled(loggedIn);
                    };
                    LongRunningTask.submit(runnable);
                }
            }
        });


        return menu;
    }

    private JMenu createGoogleMenu() {

        googleMenu = new JMenu("Google");

        final JMenuItem login = new JMenuItem("Login ... ");

        login.addActionListener(e -> {
            try {
                OAuthProvider googleProvider = OAuthUtils.getInstance().getLoadedGoogleProvider();
                if (googleProvider == null) {
                    return;
                }
                googleProvider.openAuthorizationPage();
            } catch (Exception ex) {
                MessageUtils.showErrorMessage("Error fetching oAuth tokens.  See log for details", ex);
                log.error("Error fetching oAuth tokens", ex);
            }

        });
        googleMenu.add(login);

        final JMenuItem logout = new JMenuItem("Logout ");
        logout.addActionListener(e -> {
            OAuthProvider googleProvider = OAuthUtils.getInstance().getLoadedGoogleProvider();
            if (googleProvider != null) {
                googleProvider.logout();
            }
            GoogleUtils.setProjectID(null);
        });
        googleMenu.add(logout);

        final JMenuItem projectID = new JMenuItem("Enter Project ID ...");
        projectID.addActionListener(e -> GoogleUtils.enterGoogleProjectID());
        googleMenu.add(projectID);

        googleMenu.addMenuListener(new MenuSelectedListener() {
            @Override
            public void menuSelected(MenuEvent e) {
                OAuthProvider googleProvider = OAuthUtils.getInstance().getLoadedGoogleProvider();
                boolean loggedIn = googleProvider != null && googleProvider.isLoggedIn();
                if (loggedIn && googleProvider.getCurrentUserName() != null) {
                    login.setText(googleProvider.getCurrentUserName());
                } else {
                    login.setText("Login ...");
                }
                login.setEnabled(googleProvider != null && !loggedIn);
                logout.setEnabled(loggedIn);
            }
        });

        return googleMenu;
    }


    /**
     * The Google menu is enabled dynamically to defer loading of oAuth properties until needed.  They are loaded
     * when the menu is enabled, and the menu is shown only if that succeeds.
     *
     * @return
     * @throws IOException
     */
    public void enableGoogleMenu(boolean enable) throws IOException {
        if (googleMenu != null) {
            final boolean visible = enable && OAuthUtils.getInstance().getGoogleProvider() != null;
            UIUtilities.invokeOnEventThread(() -> googleMenu.setVisible(visible));
        }
    }

    public void resetSessionActions() {
//        reloadSessionItem.setEnabled(igv.getSession().getPath() != null);
//        if (filterTracksAction != null) {
//            filterTracksAction.resetTrackFilter();
//        }
    }

    final public void doExitApplication() {

        try {
            igv.saveStateForExit();
            Frame mainFrame = igv.getMainFrame();
            PreferencesManager.getPreferences().setApplicationFrameBounds(mainFrame.getBounds());

            // Hide and close the application
            mainFrame.setVisible(false);
            mainFrame.dispose();

        } finally {
            System.exit(0);
        }
    }

    // For unit testing
    static void destroyInstance() {
        instance = null;
    }

    public synchronized void updateMenus(Genome genome) {
        if (genome != null) {
            UIUtilities.invokeOnEventThread(() -> {
                updateTracksMenu(genome);
                updateFileMenu(genome);
                editAnnotationsItem.setEnabled(genome.getGenomeHub() != null);
            });
        }
    }

    /**
     * Recursively enable or disable all menu items.
     *
     * @param enabled
     */
    public void setAllMenusEnabled(boolean enabled) {
        for (int i = 0; i < getMenuCount(); i++) {
            JMenu menu = getMenu(i);
            if (menu != null) {
                setMenuComponentsEnabled(menu, enabled);
            }
        }
    }

    private void setMenuComponentsEnabled(JMenu menu, boolean enabled) {
        menu.setEnabled(enabled);
        for (Component component : menu.getMenuComponents()) {
            if (component instanceof JMenu) {
                setMenuComponentsEnabled((JMenu) component, enabled);
            } else {
                component.setEnabled(enabled);
            }
        }
    }

    public void showRecentFilesMenu() {
        if (this.recentFilesMenu != null) this.recentFilesMenu.setVisible(true);
    }

    public static JMenuItem createBlatMenuItem() {
        JMenuItem menuItem = new JMenuItem("BLAT ...");
        menuItem.addActionListener(e -> {

            String blatSequence = MessageUtils.showInputDialog("Enter sequence to blat:");
            if (blatSequence != null) {
                if (blatSequence.length() < 20 || blatSequence.length() > 8000) {
                    MessageUtils.showMessage("BLAT sequences must be between 20 and 8000 bases in length.");
                } else {
                    BlatClient.doBlatQuery(blatSequence, "BLAT");
                }
            }
        });

        return menuItem;
    }

    private void exportTrackNames(final Collection<Track> selectedTracks) {

        if (selectedTracks.isEmpty()) {
            return;
        }

        File file = FileDialogUtils.chooseFile("Export track names",
                PreferencesManager.getPreferences().getLastTrackDirectory(),
                new File("trackNames.txt"),
                FileDialogUtils.SAVE);

        if (file == null) {
            return;
        }

        try (PrintWriter pw = new PrintWriter(new BufferedWriter(new FileWriter(file)))) {

            List<String> attributes = AttributeManager.getInstance().getVisibleAttributes();

            pw.print("Name");
            for (String att : attributes) {
                pw.print("\t" + att);
            }
            pw.println();

            for (Track track : selectedTracks) {
                //We preserve the alpha value. This is motivated by MergedTracks
                pw.print(track.getName());

                for (String att : attributes) {
                    String val = track.getAttributeValue(att);
                    pw.print("\t" + (val == null ? "" : val));
                }
                pw.println();
            }
        } catch (IOException e) {
            MessageUtils.showErrorMessage("Error writing to file", e);
            log.error(e);
        }
    }


    private JMenuItem createTrackHubItem(HubDescriptor trackHub, String id) {
        MenuAction menuAction;
        menuAction = new SelectHubTracksAction(/*"Hub: " + */trackHub.getShortLabel() + "... ", trackHub, id);
        menuAction.setToolTipText(trackHub.getLongLabel());
        JMenuItem selectHubTracksItem = new HubMenuItem(menuAction, trackHub.getDescriptionUrl());
        selectHubTracksItem.setToolTipText(trackHub.getLongLabel());
        return selectHubTracksItem;
    }

}

