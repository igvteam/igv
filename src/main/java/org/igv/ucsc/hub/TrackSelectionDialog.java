package org.igv.ucsc.hub;

import org.igv.encode.FileRecord;
import org.igv.encode.TrackChooser;
import org.igv.feature.genome.load.TrackConfig;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;
import org.igv.ui.FontManager;
import org.igv.ui.IGV;
import org.igv.ui.util.HyperlinkFactory;
import org.igv.ui.util.IconFactory;

import javax.swing.*;
import java.awt.*;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.io.IOException;
import java.lang.reflect.InvocationTargetException;
import java.util.*;
import java.util.List;
import java.util.function.Function;


/**
 * Dialog to enable selection of tracks defined by track hubs.  Modifies the "visible" property of
 * supplied track configurations.
 */
public class TrackSelectionDialog extends JDialog {

    private static Logger log = LogManager.getLogger(TrackSelectionDialog.class);

    // Keyed by hub url and genome id -- a hub's track groups differ per genome
    private static Map<String, TrackSelectionDialog> hubSelectionDialogs = new HashMap<>();

    private Hub hub;
    private boolean autoselectDefaults;
    private ArrayList<CollapsiblePanel> categoryPanels;
    private boolean canceled = true;
    JTextPane messagePane;
    private JLabel genomeLabel;
    private Set<String> loadedTrackPaths;   // as of the dialog's opening, for "Reset Selections"

    public static TrackSelectionDialog getTrackHubSelectionDialog(
            Hub hub,
            String genomeId,
            String genomeName,
            Set<String> loadedTrackPaths,
            boolean autoselectDefaults,
            String message) {

        TrackSelectionDialog dialog;
        String key = hub.getUrl() + "#" + genomeId;
        // The dialog edits the track configurations of its hub object, so it cannot be reused for another with the same url
        if (hubSelectionDialogs.containsKey(key) && hubSelectionDialogs.get(key).hub == hub && !autoselectDefaults) {
            dialog = hubSelectionDialogs.get(key);
            dialog.autoselectDefaults = autoselectDefaults;
        } else {
            Frame owner = IGV.getInstance().getMainFrame();
            List<TrackConfigContainer> groups = hub.getGroupedTrackConfigurations(genomeId);
            int unsupportedTrackCount = hub.getUnsupportedTrackCount(genomeId);
            Set<String> unsupportedTrackTypes = hub.getUnsupportedTrackTypes(genomeId);
            dialog = new TrackSelectionDialog(hub, groups, unsupportedTrackCount, unsupportedTrackTypes, autoselectDefaults, owner);
            hubSelectionDialogs.put(key, dialog);
        }
        dialog.loadedTrackPaths = loadedTrackPaths;
        dialog.resetSelectionBoxes(loadedTrackPaths);
        dialog.canceled = true;   // A reused dialog must not inherit a previous OK (closing with the window X is a cancel)

        // The same hub tracks can serve genomes of different names (hg38, hg38_1kg), so set on each use
        dialog.genomeLabel.setText("Genome: " + genomeName);
        dialog.setMessage(message);

        return dialog;
    }

    private TrackSelectionDialog(Hub hub,
                                 List<TrackConfigContainer> trackConfigContainers,
                                 int unsupportedTrackCount,
                                 Set<String> unsupportedTrackTypes,
                                 boolean autoselectDefaults,
                                 Frame owner) {
        super(owner);
        setModal(true);
        this.autoselectDefaults = autoselectDefaults;
        this.hub = hub;
        init(trackConfigContainers, unsupportedTrackCount, unsupportedTrackTypes);
        fitToScreen(this, getOwner(), 1200, 1000);
    }

    /**
     * Size a dialog to its owner, up to the given maximum, and center it on the owner.  The dialog is kept within the
     * usable area of the owner's screen, which excludes the taskbar, so that the buttons at the bottom can be reached.
     * The owner itself can extend beyond that area.
     */
    static void fitToScreen(Window dialog, Window owner, int maxWidth, int maxHeight) {
        GraphicsConfiguration gc = owner.getGraphicsConfiguration();
        Rectangle screen = gc.getBounds();
        Insets insets = Toolkit.getDefaultToolkit().getScreenInsets(gc);
        screen = new Rectangle(screen.x + insets.left, screen.y + insets.top,
                screen.width - insets.left - insets.right, screen.height - insets.top - insets.bottom);

        Rectangle ownerBounds = owner.getBounds();
        dialog.setSize(new Dimension(Math.min(Math.min(ownerBounds.width, screen.width), maxWidth),
                Math.min(Math.min(ownerBounds.height, screen.height), maxHeight)));
        dialog.setLocationRelativeTo(owner);
        Point location = dialog.getLocation();
        dialog.setLocation(Math.max(screen.x, Math.min(location.x, screen.x + screen.width - dialog.getWidth())),
                Math.max(screen.y, Math.min(location.y, screen.y + screen.height - dialog.getHeight())));
    }

    /**
     * Called when hub dialog is reused.  Update the selection box state to reflect currently loaded tracks, which
     * could have changed since last invocation.
     *
     * @param loadedTrackPaths
     */
    private void resetSelectionBoxes(Set<String> loadedTrackPaths) {
        for (CollapsiblePanel collapsiblePanel : categoryPanels) {
            collapsiblePanel.resetSelectionBoxes(loadedTrackPaths);
        }
    }

    public void setMessage(String message) {
        if (messagePane != null) {
            JPanel topPanel = (JPanel) messagePane.getParent();
            boolean hasMessage = message != null && !message.isEmpty();

            if (hasMessage) {
                messagePane.setText(message);
                if (topPanel == null) {
                    // Find the top panel and add the message pane to it
                    JPanel mainPanel = (JPanel) getRootPane().getContentPane().getComponent(0);
                    topPanel = (JPanel) mainPanel.getComponent(0);
                    topPanel.add(messagePane, 0);
                }
                messagePane.setVisible(true);

            } else {
                if (topPanel != null) {
                    topPanel.remove(messagePane);
                }
                messagePane.setVisible(false);
            }

            if (topPanel != null) {
                topPanel.revalidate();
                topPanel.repaint();
            }
        }
    }

    void init(List<TrackConfigContainer> trackConfigContainers, int unsupportedTrackCount, Set<String> unsupportedTrackTypes) {

        setTitle(this.hub.getLongLabel());

        categoryPanels = new ArrayList<>();

        JPanel mainPanel = new JPanel();
        mainPanel.setLayout(new BorderLayout());
        add(mainPanel);

        JPanel topPanel = new JPanel();
        topPanel.setLayout(new BoxLayout(topPanel, BoxLayout.Y_AXIS));

        messagePane = new JTextPane();
        messagePane.setBorder(BorderFactory.createEmptyBorder(30, 5, 20, 5));
        messagePane.setFont(FontManager.getFont(Font.BOLD, 16));
        messagePane.setEditable(false);
        messagePane.setVisible(false);
        // The messagePane is now added dynamically in setMessage()

        // Identify the genome the tracks are for -- a hub's tracks differ per genome
        JPanel genomePanel = new JPanel();
        ((FlowLayout) genomePanel.getLayout()).setAlignment(FlowLayout.LEFT);
        genomePanel.setBorder(BorderFactory.createEmptyBorder(2, 6, 0, 0));
        genomeLabel = new JLabel();
        genomeLabel.setFont(genomeLabel.getFont().deriveFont(Font.BOLD));
        genomePanel.add(genomeLabel);
        topPanel.add(genomePanel);

        for (Hub h : hub.getHubs()) {
            topPanel.add(getLabeledHyperlink("Hub URL: ", h.getUrl()));
            String descriptionURL = h.getDescriptionURL();

            if (descriptionURL != null) {
                topPanel.add(getLabeledHyperlink("Description: ", descriptionURL));
            }
        }
        if (unsupportedTrackCount > 0) {
            JPanel notePanel = new JPanel();
            ((FlowLayout) notePanel.getLayout()).setAlignment(FlowLayout.LEFT);
            notePanel.setBorder(BorderFactory.createEmptyBorder(2, 6, 0, 0));
            String types = unsupportedTrackTypes.isEmpty() ? "." :
                    ": " + String.join(", ", unsupportedTrackTypes) + ".";
            notePanel.add(new JLabel((unsupportedTrackCount == 1 ?
                    "1 track is not shown because IGV does not support its type" :
                    unsupportedTrackCount + " tracks are not shown because IGV does not support their types") + types));
            topPanel.add(notePanel);
        }

        // Panel for select all/none
        JPanel topButtonPanel = new JPanel();
        topButtonPanel.setLayout(new BorderLayout());

        JPanel expandButtonPanel = new JPanel();
        expandButtonPanel.setLayout(new FlowLayout(FlowLayout.RIGHT));
        JButton expandAllButton = new JButton("Expand All");
        expandAllButton.addActionListener(e -> {
            categoryPanels.forEach(cp -> cp.expand());
            this.revalidate();
        });
        expandButtonPanel.add(expandAllButton);

        JButton collapseAllButton = new JButton("Collapse All");
        collapseAllButton.addActionListener(e -> {
            categoryPanels.forEach(cp -> cp.collapse());
            this.revalidate();
        });
        expandButtonPanel.add(collapseAllButton);
        topButtonPanel.add(expandButtonPanel, BorderLayout.EAST);

        // Search button.
        JButton searchButton = createSearchButton("Search " + hub.getShortLabel(), categoryPanels, (selectedCount) -> {
            categoryPanels.stream().forEach(p -> p.updateLabel());
            showSelections();
            return null;
        });
        JPanel searchButtonPanel = new JPanel();
        searchButtonPanel.setLayout(new FlowLayout(FlowLayout.LEFT));
        searchButtonPanel.add(searchButton);

        JButton resetButton = new JButton("Reset Selections");
        resetButton.setToolTipText("Restore the selections the dialog opened with");
        resetButton.addActionListener(e -> resetSelectionBoxes(loadedTrackPaths));
        searchButtonPanel.add(resetButton);
        topButtonPanel.add(searchButtonPanel, BorderLayout.WEST);

        topPanel.add(topButtonPanel);
        mainPanel.add(topPanel, BorderLayout.NORTH);

        // Panel for category boxes
        JPanel categoryContainer = new JPanel();
        categoryContainer.setLayout(new BoxLayout(categoryContainer, BoxLayout.Y_AXIS));
        JScrollPane scrollPane = new JScrollPane(categoryContainer);
        mainPanel.add(scrollPane, BorderLayout.CENTER);

        // Loop through track groups
        for (TrackConfigContainer configGroup : trackConfigContainers) {
            categoryContainer.add(Box.createVerticalStrut(10));
            CollapsiblePanel categoryPanel = createCategoryPanel(configGroup, false);
            categoryContainer.add(categoryPanel);
            categoryPanels.add(categoryPanel);
        }



        JPanel buttonPanel = new JPanel();
        ((FlowLayout) buttonPanel.getLayout()).setAlignment(FlowLayout.RIGHT);

        JButton cancelButton = new JButton("Cancel");
        cancelButton.addActionListener(e -> {
            canceled = true;
            setVisible(false);
        });

        JButton okButton = new JButton("OK");
        okButton.addActionListener(e -> {
            canceled = false;
            setVisible(false);
        });

//        if (Globals.IS_MAC) {
//            buttonPanel.add(cancelButton);
//            buttonPanel.add(okButton);
//        } else {
        buttonPanel.add(okButton);
        buttonPanel.add(cancelButton);
        //}

        getRootPane().setDefaultButton(okButton);

        mainPanel.add(buttonPanel, BorderLayout.SOUTH);
    }

    /**
     * Make the selections visible after a search by opening the groups that have selected tracks.
     */
    private void showSelections() {
        for (CollapsiblePanel panel : categoryPanels) {
            if (panel.hasSelections()) {
                panel.expand();
            }
        }
        this.revalidate();
    }

    private JPanel getLabeledHyperlink(String label, String url) {
        JPanel hubURLPanel = new JPanel();
        ((FlowLayout) hubURLPanel.getLayout()).setAlignment(FlowLayout.LEFT);
        hubURLPanel.setBorder(BorderFactory.createEmptyBorder(2, 6, 0, 0));
        hubURLPanel.add(new JLabel(label));
        hubURLPanel.add(HyperlinkFactory.createLink(url, url));
        return hubURLPanel;
    }


    public boolean isCanceled() {
        return canceled;
    }

    /**
     * Create a JPanel for a particular track category, including a label and checkboxes for contained tracks.
     *
     * @param configGroup
     * @return
     */
    private CollapsiblePanel createCategoryPanel(TrackConfigContainer configGroup, boolean search) {

        boolean autoselectGenes = this.autoselectDefaults && configGroup.name.toLowerCase().equals("genes");

        return new CollapsiblePanel(configGroup, autoselectGenes, search);
    }


    /**
     * Convenience method to extract and return selected track configurations.
     *
     * @return
     */
    public List<TrackConfig> getSelectedConfigs() {

        List<TrackConfig> selectedConfigs = new ArrayList<>();
        for (CollapsiblePanel collapsiblePanel : categoryPanels) {
            selectedConfigs.addAll(collapsiblePanel.getSelectedTracks());
        }
        return selectedConfigs;
    }

    static class CheckBoxWrapper {

        CheckBox checkBox;
        JCheckBox jCheckBox;

        public CheckBoxWrapper(CollapsiblePanel.SelectionBox.CheckboxType checkboxType) {
            if (checkboxType == CollapsiblePanel.SelectionBox.CheckboxType.SWING) {
                jCheckBox = new JCheckBox();
            } else {
                checkBox = new CheckBox();
            }
        }

        public JComponent getComponent() {
            return checkBox != null ? checkBox : jCheckBox;
        }

        public void setSelected(boolean selected) {
            if (checkBox != null) {
                checkBox.setSelected(selected);
            } else {
                jCheckBox.setSelected(selected);
            }
        }

        public boolean isSelected() {
            return checkBox != null ? checkBox.isSelected() : jCheckBox.isSelected();
        }

        public void setActionListener(ActionListener l) {
            if (checkBox != null) {
                checkBox.setActionListener(l);
            } else {
                jCheckBox.addActionListener(l);
            }
        }

        public void setEnabled(boolean enabled) {
            if (checkBox != null) {
                checkBox.setEnabled(enabled);
            } else {
                jCheckBox.setEnabled(enabled);
            }
        }

        public boolean isEnabled() {
            return checkBox != null ? checkBox.isEnabled() : jCheckBox.isEnabled();
        }
    }

    static class CheckBox extends JLabel {

        boolean selected = false;
        Icon checkedIcon;
        Icon uncheckedIcon;
        private ActionListener actionListener;

        public CheckBox() {

            this.checkedIcon = IconFactory.getInstance().getIcon(IconFactory.IconID.CHECKBOX);
            this.uncheckedIcon = IconFactory.getInstance().getIcon(IconFactory.IconID.CHECKBOX_UNCHECKED);
            setIcon(selected ? checkedIcon : uncheckedIcon);
            this.setVerticalAlignment(SwingConstants.BOTTOM);
            setSize(new Dimension(16, 16));

            addMouseListener(new MouseAdapter() {
                @Override
                public void mouseReleased(MouseEvent e) {
                    setSelected(!selected);
                    if (actionListener != null) {
                        actionListener.actionPerformed(new ActionEvent(this, 0, ""));
                    }
                }
            });
        }

        public void setSelected(boolean selected) {
            this.selected = selected;
            setIcon(selected ? checkedIcon : uncheckedIcon);
        }

        public boolean isSelected() {
            return selected;
        }

        public void setActionListener(ActionListener l) {
            this.actionListener = l;
        }

        @Override
        public Dimension getPreferredSize() {
            return new Dimension(16, 16);
        }
    }

    public static JButton createSearchButton(String label, List<CollapsiblePanel> panels, Function<Integer, Void> callback) {

        JButton searchButton = new JButton("Search");

        searchButton.addActionListener(e -> {

            Set<String> attributeNames = new LinkedHashSet<>();
            attributeNames.add("Name");
            attributeNames.add("Description");
            if (panels.size() > 1) {
                attributeNames.add("Group");
            }
            //attributeNames.add("Format");

            Map<FileRecord, CollapsiblePanel.SelectionBox> recordSelectionBoxMap = new HashMap<>();

            List<FileRecord> records = new ArrayList<>();

            for (CollapsiblePanel panel : panels) {

                for (CollapsiblePanel.SelectionBox selectionBox : panel.selectionBoxes) {

                    if (selectionBox.isEnabled()) {

                        TrackConfig trackConfig = selectionBox.getTrackConfig();
                        // A new map for the search table; the track config itself is not modified
                        final Map<String, String> trackConfigAttributes = trackConfig.attributes;
                        Map<String, String> attributes = new LinkedHashMap<>();
                        if (trackConfigAttributes != null) {
                            attributes.putAll(trackConfigAttributes);
                            attributeNames.addAll(trackConfigAttributes.keySet());
                        }
                        // Set last so these take precedence over hub metadata of the same name
                        attributes.put("Group", panel.containerLabel());
                        attributes.put("Name", trackConfig.name);
                        attributes.put("Description", trackConfig.description);
                        //attributes.put("Format", trackConfig.format);

                        final FileRecord record = new FileRecord(trackConfig.url, attributes);
                        record.setSelected(selectionBox.isSelected());
                        records.add(record);
                        recordSelectionBoxMap.put(record, selectionBox);
                    }
                }
            }


            List<String> headings = new ArrayList<>(attributeNames);
            // Limit # of columns
            if (headings.size() > 15) {
                headings = headings.subList(0, 15);
            }

            Frame owner = IGV.hasInstance() ? IGV.getInstance().getMainFrame() : null;

            TrackChooser chooser = new TrackChooser(
                    owner,
                    headings,
                    records,
                    label);

            if (owner != null) {
                fitToScreen(chooser, owner, 1200, 800);
            }
            chooser.setVisible(true);

            if (!chooser.isCanceled()) {
                Set<FileRecord> selectedRecords = new HashSet<>(chooser.getSelectedRecords());
                for (Map.Entry<FileRecord, CollapsiblePanel.SelectionBox> entry : recordSelectionBoxMap.entrySet()) {
                    entry.getValue().setSelected(selectedRecords.contains(entry.getKey()));
                }
                callback.apply(selectedRecords.size());
            }
        });
        return searchButton;
    }


    /**
     * main for testing and development
     *
     * @param args
     * @throws InterruptedException
     * @throws InvocationTargetException
     * @throws IOException
     */
    public static void main(String[] args) throws InterruptedException, InvocationTargetException, IOException {

        String hubFile = "https://hgdownload.soe.ucsc.edu/gbdb/hs1/hubs/public/hub.txt";

        Hub hub = HubParser.loadHub(hubFile);

        List<TrackConfigContainer> groupedTrackConfigurations = hub.getGroupedTrackConfigurations("hs1");

        final TrackSelectionDialog dlf = new TrackSelectionDialog(hub, groupedTrackConfigurations, 0, Collections.emptySet(), true, null);
        dlf.setSize(new Dimension(800, 600));
        dlf.setVisible(true);

        for (TrackConfig config : dlf.getSelectedConfigs()) {
            System.out.println(config.name);
        }
    }

}
