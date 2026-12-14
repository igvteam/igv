package org.igv.track;

import org.igv.Globals;
import org.igv.data.AbstractDataSource;
import org.igv.data.DataTile;
import org.igv.feature.BasicFeature;
import org.igv.feature.FeatureUtils;
import org.igv.feature.IGVFeature;
import org.igv.feature.LocusScore;
import org.igv.feature.genome.Genome;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.util.collections.CollUtils;
import org.igv.util.collections.FloatArrayList;
import org.igv.util.collections.IntArrayList;
import htsjdk.tribble.Feature;

import java.util.*;

/**
 * Implementation of FeatureSource that wraps a list or map of features for the
 * entire genome.  Instances are typically created by parsing a bed or gff file.  This
 * is a legacy implementation, and does not scale to large feature tracks.
 * <p/>
 * User: jrobinso
 * Date: Jan 31, 2010
 */
public class FeatureCollectionSource<T extends Feature> implements FeatureSource<T> {

    private DataType type;

    private Map<String, List<T>> featureMap;

    CoverageDataSource coverageData;

    Genome genome;

    Object header;  // usually null

    public FeatureCollectionSource(Iterable<T> allFeatures, Genome genome) {
        this.genome = genome;
        initFeatures(allFeatures);
        coverageData = new CoverageDataSource(genome);
        coverageData.computeGenomeCoverage();
      //  sampleGenomeFeatures();
    }

    public List<LocusScore> getCoverageScores(String chr, int startLocation, int endLocation, int zoom) {
        return coverageData == null ? Collections.<LocusScore>emptyList() :
                coverageData.getSummaryScoresForRange(chr, startLocation, endLocation, zoom);
    }

    /**
     * Return features over the interval as an iterator
     * @param chr
     * @param start
     * @param end
     * @return
     */
    public Iterator<T> getFeatures(String chr, int start, int end) {
        return getFeatureList(chr, start, end).iterator();
    }

    public List<T> getFeatureList(String chr, int start, int end) {

        List<T> features = featureMap.get(chr);
        if (features == null) {
            return Collections.emptyList();
        }
        List<T> filteredFeatures = CollUtils.filter(features, FeatureUtils.getOverlapPredicate(chr, start, end));
        return filteredFeatures;
    }

    public List<T> getFeatures(String chr) {
        return featureMap.get(chr);
    }

    @Override
    public int getFeatureWindowSize() {
        return FeatureSource.super.getFeatureWindowSize();
    }

    private void initFeatures(Iterable<T> allFeatures) {
        // Separate features by chromosome

            featureMap = new HashMap<>();
            for (T f : allFeatures) {

                String chr = genome != null ? genome.getCanonicalChrName(f.getChr()) : f.getChr();

                List<T> fList = featureMap.get(chr);
                if (fList == null) {
                    fList = new ArrayList<>();
                    featureMap.put(chr, fList);
                }
                fList.add(f);
            }

            for (List<T> featureList : featureMap.values()) {
                FeatureUtils.sortFeatureList(featureList);
            }

            if (featureMap.size() < 100 && genome != null && genome.supportsWholeGenomeView()) {
             //   sampleGenomeFeatures();
            }
    }


    private void setFeatures(String chr, List<T> features) {
        FeatureUtils.sortFeatureList(features);
        featureMap.put(chr, features);
    }

    public DataType getType() {
        return type;
    }

    public void setType(DataType type) {
        this.type = type;
    }

    @Override
    public Object getHeader() {
        return header;
    }

    public void setHeader(Object header) {
        this.header = header;
    }

    @SuppressWarnings("unchecked")
    protected void sampleGenomeFeatures() {

        if(genome == null) return;

        List<T> chrAllFeatures = new ArrayList<>(1000);
        int sampleLength = (int) ((double) genome.getWGLength() / (1000 * 700));
        int lastFeaturePosition = -1;
        for (String chr : genome.getLongChromosomeNames()) {
            List<T> features = getFeatures(chr);
            if (features != null) {
                long offset = genome.getCumulativeOffset(chr);
                for (T feature : features) {
                    if (feature instanceof IGVFeature) {
                        IGVFeature f = (IGVFeature) feature;
                        int genStart = (int) ((offset + f.getStart()) / 1000);
                        int genEnd = (int) ((offset + f.getEnd()) / 1000);
                        if (genEnd > lastFeaturePosition + sampleLength) {
                            BasicFeature f2 = new BasicFeature(Globals.CHR_ALL, genStart, genEnd);
                            if (f instanceof BasicFeature) {
                                BasicFeature bf = (BasicFeature) f;
                                f2.setThickEnd((int) ((offset + bf.getThickEnd()) / 1000));
                                f2.setThickStart((int) ((offset + bf.getThickStart()) / 1000));
                                f2.setName(f.getName());
                            }
                            chrAllFeatures.add((T) f2);

                            lastFeaturePosition = genEnd;
                        }
                    }
                }
            }
        }

        setFeatures(Globals.CHR_ALL, chrAllFeatures);
    }



    class CoverageDataSource extends AbstractDataSource {

        int windowSize = 1000;
        double dataMin = 0;
        double dataMax = 0;

        Map<String, DataTile> dataCache = new HashMap();

        CoverageDataSource(Genome genome) {
            super(genome);
        }

        protected DataTile getRawData(String chr, int startLocation, int endLocation) {


            DataTile coverageData = dataCache.get(chr);
            if (coverageData == null) {
                coverageData = computeCoverage(chr, startLocation, endLocation);
                dataCache.put(chr, coverageData);
            }
            return coverageData;

        }

        @Override
        protected List<LocusScore> getPrecomputedSummaryScores(String chr, int startLocation, int endLocation, int zoom) {
            return null;  //To change body of implemented methods use File | Settings | File Templates.
        }

        @Override
        public int getLongestFeature(String chr) {
            return windowSize;
        }

        public double getDataMax() {
            return dataMax;
        }

        public double getDataMin() {
            return dataMin;
        }

        public DataType getDataType() {
            return DataType.OTHER;  //To change body of implemented methods use File | Settings | File Templates.
        }

        // This won't work for large track!

        private DataTile computeCoverage(String chr, int start, int end) {

            int nBins = (end - start) / windowSize + 1;
            int[] starts = new int[nBins];
            int[] ends = new int[nBins];
            for (int i = 0; i < nBins; i++) {
                starts[i] = start + i * windowSize;
                ends[i] = starts[i] + windowSize;
            }
            float[] values = new float[nBins];
            List<T> features = featureMap.get(chr);
            if (features != null) {
                for (Feature f : features) {
                    int startBin = f.getStart() / windowSize;
                    int endBin = Math.min(f.getEnd(), end) / windowSize;
                    for (int i = startBin; i < endBin; i++) {
                        values[i] = values[i] + 1;
                        dataMax = Math.max(dataMax, values[i]);
                    }
                }
            }
            return new DataTile(starts, ends, values, null);

        }

        protected void computeGenomeCoverage() {
            int nBins = 1000;
            IntArrayList starts = new IntArrayList();
            IntArrayList ends = new IntArrayList();
            FloatArrayList values = new FloatArrayList();

            double step = ((double) genome.getWGLength() / 1000) / nBins;

            // Bins are clipped to the chromosome extent, so a bin never spans a chromosome boundary.  Only bins
            // with features are recorded, an empty bin would be merged with its neighbor when summarized.
            for (String chr : genome.getLongChromosomeNames()) {
                List<T> features = featureMap.get(chr);
                if (features != null) {
                    long offset = genome.getCumulativeOffset(chr);
                    int chrStart = (int) (offset / 1000);
                    int chrEnd = (int) ((offset + genome.getChromosome(chr).getLength()) / 1000);
                    int firstBin = Math.min(nBins - 1, (int) (chrStart / step));
                    int lastBin = Math.min(nBins - 1, (int) (chrEnd / step));
                    float[] chrValues = new float[lastBin - firstBin + 1];
                    for (Feature f : features) {
                        int genStart = (int) ((offset + f.getStart()) / 1000);
                        int genEnd = (int) ((offset + f.getEnd()) / 1000);
                        int binStart = Math.max(firstBin, Math.min(lastBin, (int) (genStart / step)));
                        int binEnd = Math.max(firstBin, Math.min(lastBin, (int) (genEnd / step)));
                        for (int i = binStart; i <= binEnd; i++) {
                            chrValues[i - firstBin] = chrValues[i - firstBin] + 1;
                            dataMax = Math.max(dataMax, chrValues[i - firstBin]);
                        }

                    }
                    for (int i = firstBin; i <= lastBin; i++) {
                        if (chrValues[i - firstBin] > 0) {
                            starts.add(Math.max(chrStart, (int) (i * step)));
                            ends.add(Math.min(chrEnd, (int) ((i + 1) * step)));
                            values.add(chrValues[i - firstBin]);
                        }
                    }
                }
            }

            dataCache.put(Globals.CHR_ALL, new DataTile(starts.toArray(), ends.toArray(), values.toArray(), null));
        }


        public String getValueString(String chr, double position, ReferenceFrame frame) {

            int zoom = Math.max(0, frame.getZoom());
            List<LocusScore> scores = getSummaryScoresForRange(chr, (int) position - 10, (int) position + 10, zoom);

            // give a 2 pixel window, otherwise very narrow features will be missed.
            double bpPerPixel = frame.getScale();
            int minWidth = (int) (2 * bpPerPixel);    /* * */

            if (scores == null) {
                return "";
            } else {
                LocusScore score = (LocusScore) FeatureUtils.getFeatureAt(position, minWidth, scores);
                return score == null ? "" : "Mean count: " + score.getScore();
            }
        }


    }


}
