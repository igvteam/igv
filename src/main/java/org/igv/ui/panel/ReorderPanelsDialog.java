/*
 * Created by JFormDesigner on Mon May 16 00:05:02 EDT 2011
 */

package org.igv.ui.panel;

import java.awt.*;
import java.awt.event.*;
import java.util.ArrayList;
import javax.swing.*;
import javax.swing.border.*;

import org.igv.track.Track;
import org.igv.ui.IGV;
import org.igv.ui.util.*;

/**
 * @author Stan Diamond
 */
public class ReorderPanelsDialog extends org.igv.ui.IGVDialog  {

    private boolean canceled = false;

    public ReorderPanelsDialog(Frame owner) {
        super(owner);
        initComponents();
        init();
    }


    public void init() {
        MainPanel mainPanel = IGV.getInstance().getMainPanel();
        java.util.List<Wrapper> wrappers = new ArrayList();
        if (mainPanel.isLegacyLayout()) {
            // 2.X panel layout, reorder the panels rather than the individual tracks
            setTitle("Reorder Panels");
            label1.setText("To reorder panels drag and drop entries in the list below.");
            pack();
            setLocationRelativeTo(getOwner());
            for (String panelName : mainPanel.getPanelNames()) {
                wrappers.add(new Wrapper(panelName, mainPanel.getPanelTracks(panelName)));
            }
        } else {
            JLabel note = new JLabel("<html>NOTE: You can also reorder tracks interactively in the IGV window by clicking on the " +
                    "track handle and dragging it to a new location.</html>");
            note.setBorder(new EmptyBorder(8, 0, 0, 0));
            contentPanel.add(note, BorderLayout.SOUTH);
            for (TrackPanel pane : mainPanel.getTrackPanels()) {
                wrappers.add(new Wrapper(pane));
            }
        }
        list.setElements(wrappers);
    }

    private void okButtonActionPerformed(ActionEvent e) {
        setVisible(false);
        java.util.List<String> orderedNames = new ArrayList();
        java.util.List<TrackPanel> orderedPanels = new ArrayList();
        for(Object obj : list.getElements()) {
            Wrapper w = (Wrapper) obj;
            orderedNames.add(w.panelName);
            orderedPanels.add(w.panel);
        }
        MainPanel mainPanel = IGV.getInstance().getMainPanel();
        if (mainPanel.isLegacyLayout()) {
            mainPanel.reorderLegacyPanels(orderedNames);
        } else {
            mainPanel.reorderTrackPanels(orderedPanels);
        }
    }

    private void cancelButtonActionPerformed(ActionEvent e) {
        canceled = true;
        setVisible(false);
    }

    public boolean isCanceled() {
        return canceled;
    }

    private void initComponents() {
        // JFormDesigner - Component initialization - DO NOT MODIFY  //GEN-BEGIN:initComponents
        // Generated using JFormDesigner non-commercial license
        dialogPane = new JPanel();
        contentPanel = new JPanel();
        scrollPane1 = new JScrollPane();
        list = new ReorderableJList();
        label1 = new JLabel();
        buttonBar = new JPanel();
        okButton = new JButton();
        cancelButton = new JButton();

        //======== this ========
        setTitle("Reorder Tracks");
        setDefaultCloseOperation(WindowConstants.DISPOSE_ON_CLOSE);
        Container contentPane = getContentPane();
        contentPane.setLayout(new BorderLayout());

        //======== dialogPane ========
        {
            dialogPane.setBorder(new EmptyBorder(12, 12, 12, 12));
            dialogPane.setLayout(new BorderLayout());

            //======== contentPanel ========
            {
                contentPanel.setLayout(new BorderLayout());

                //======== scrollPane1 ========
                {
                    scrollPane1.setViewportView(list);
                }
                contentPanel.add(scrollPane1, BorderLayout.CENTER);

                //---- label1 ----
                label1.setText("To reorder tracks drag and drop entries in the list below.");
                contentPanel.add(label1, BorderLayout.NORTH);
            }
            dialogPane.add(contentPanel, BorderLayout.CENTER);

            //======== buttonBar ========
            {
                buttonBar.setBorder(new EmptyBorder(12, 0, 0, 0));
                buttonBar.setLayout(new GridBagLayout());
                ((GridBagLayout)buttonBar.getLayout()).columnWidths = new int[] {0, 85, 80};
                ((GridBagLayout)buttonBar.getLayout()).columnWeights = new double[] {1.0, 0.0, 0.0};

                //---- okButton ----
                okButton.setText("OK");
                okButton.addActionListener(new ActionListener() {
                    public void actionPerformed(ActionEvent e) {
                        okButtonActionPerformed(e);
                    }
                });
                buttonBar.add(okButton, new GridBagConstraints(1, 0, 1, 1, 0.0, 0.0,
                    GridBagConstraints.CENTER, GridBagConstraints.BOTH,
                    new Insets(0, 0, 0, 5), 0, 0));

                //---- cancelButton ----
                cancelButton.setText("Cancel");
                cancelButton.addActionListener(new ActionListener() {
                    public void actionPerformed(ActionEvent e) {
                        cancelButtonActionPerformed(e);
                    }
                });
                buttonBar.add(cancelButton, new GridBagConstraints(2, 0, 1, 1, 0.0, 0.0,
                    GridBagConstraints.CENTER, GridBagConstraints.BOTH,
                    new Insets(0, 0, 0, 0), 0, 0));
            }
            dialogPane.add(buttonBar, BorderLayout.SOUTH);
        }
        contentPane.add(dialogPane, BorderLayout.CENTER);
        pack();
        setLocationRelativeTo(getOwner());
        // JFormDesigner - End of component initialization  //GEN-END:initComponents
    }

    static class Wrapper {
        String panelName;
        String printName;
        TrackPanel panel;   // Null with the 2.X panel layout
        Wrapper(TrackPanel panel) {
            this(panel.getName(), panel.getTracks());
            this.panel = panel;
        }

        Wrapper(String panelName, java.util.List<Track> tracks) {
            this.panelName = panelName;

            StringBuffer buffer = new StringBuffer(50);
            int nChars = 0;
            for(Track track : tracks) {
                if(nChars > 0) {
                    buffer.append(", ");
                }
                nChars += track.getName().length();
                buffer.append(track.getName());
            }
            this.printName = nChars > 0 ? buffer.toString() : panelName;

        }

        public String toString() {
            return printName;
        }
    }

    // JFormDesigner - Variables declaration - DO NOT MODIFY  //GEN-BEGIN:variables
    // Generated using JFormDesigner non-commercial license
    private JPanel dialogPane;
    private JPanel contentPanel;
    private JScrollPane scrollPane1;
    private ReorderableJList list;
    private JLabel label1;
    private JPanel buttonBar;
    private JButton okButton;
    private JButton cancelButton;
    // JFormDesigner - End of variables declaration  //GEN-END:variables
}
