package org.igv.ultima;

import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import org.igv.alignment.Alignment;
import org.igv.alignment.SAMAlignment;
import org.igv.logging.LogManager;
import org.igv.logging.Logger;

/*
 * misc utilities to handle flow base (Ultima) data
 */
public class FlowUtil {

    private static final Logger log = LogManager.getLogger(FlowUtil.class);
    private static final String HD_ATTR_MQ = "mq";
    private static final String TRANSIENT_TP = "igv.denseTp";

    public static final String TAG_T0 = "t0";
    public static final double MIN_PROB_DEFAULT = 0.01;
    public static String ATTR_TP = "tp";
    private static String RG_ATTR_PL = "PL";
    private static String RG_ATTR_MC = "mc";
    private static String RG_ATTR_PL_ULTIMA = "ULTIMA";

    static public boolean isFlow(SAMRecord record) {

        return isUltimaFlowReadGroup(record.getReadGroup()) && hasTp(record);
    }

    static public boolean isFlow(Alignment alignment) {

        return (alignment instanceof SAMAlignment) && isFlow(((SAMAlignment)alignment).getRecord());
    }

    public static boolean isUltimaFlowReadGroup(SAMReadGroupRecord readGroup) {

        // must have a read group to begin with
        if ( readGroup == null )
            return false;

        // modern files have an ultima platform
        if ( RG_ATTR_PL_ULTIMA.equals(readGroup.getAttribute(RG_ATTR_PL)) )
            return true;

        // fall back on the presence of an mc (max-class)
        if ( readGroup.getAttribute(RG_ATTR_MC) != null )
            return true;

        // if here, probably not an ultima flow read group
        return false;
    }

    /**
     * True if the record carries tp, or is in a file whose @HD has mq (sparse tp omits the tag when all zeros).
     */
    public static boolean hasTp(SAMRecord record) {

        return record.hasAttribute(ATTR_TP) || getMq(record) >= 0;
    }

    /**
     * The dense per-base tp array of a record, or null if it can not be decoded.
     * Accepts the dense tp:B:c, and the sparse tp:Z, which holds one of + - 0 for each base with QUAL below @HD mq
     * (mq is a single Phred+33 character). An absent tp is all zeros when @HD has mq.
     */
    public static byte[] getTp(SAMRecord record) {

        final Object cached = record.getTransientAttribute(TRANSIENT_TP);
        if ( cached != null )
            return (byte[])cached;

        final Object value = record.getAttribute(ATTR_TP);
        byte[] tp = null;
        if ( value instanceof byte[] ) {
            tp = (byte[])value;
        } else if ( value == null || value instanceof String ) {
            tp = expandSparseTp((String)value, record);
        }
        if ( tp != null )
            record.setTransientAttribute(TRANSIENT_TP, tp);

        return tp;
    }

    // quality cutoff from @HD mq, or -1 if absent or not exactly one Phred+33 character
    private static int getMq(SAMRecord record) {

        if ( record.getHeader() == null )
            return -1;
        final String mq = record.getHeader().getAttribute(HD_ATTR_MQ);
        if ( mq == null || mq.length() != 1 || mq.charAt(0) < '!' || mq.charAt(0) > '~' )
            return -1;

        return mq.charAt(0) - 33;
    }

    private static byte[] expandSparseTp(String sparse, SAMRecord record) {

        final int mq = getMq(record);
        if ( mq < 0 ) {
            log.warn("Sparse tp ignored for read " + record.getReadName() + ": @HD mq is missing or not a single character");
            return null;
        }

        final byte[] quals = record.getBaseQualities();
        final byte[] tp = new byte[quals.length];
        if ( sparse == null )
            return tp;
        final int n = sparse.length();
        int next = 0;
        for ( int i = 0 ; i < quals.length ; i++ ) {
            if ( quals[i] >= mq )
                continue;
            final char c = (next < n) ? sparse.charAt(next++) : 0;
            if ( c == '+' ) {
                tp[i] = 1;
            } else if ( c == '-' ) {
                tp[i] = -1;
            } else if ( c != '0' ) {
                log.warn("Sparse tp ignored for read " + record.getReadName() + ": too short or invalid character");
                return null;
            }
        }
        if ( next != n ) {
            log.warn("Sparse tp ignored for read " + record.getReadName() + ": has more characters than bases below mq");
            return null;
        }

        return tp;
    }
}
