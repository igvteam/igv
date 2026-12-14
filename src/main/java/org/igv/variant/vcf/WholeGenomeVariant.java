package org.igv.variant.vcf;

import org.igv.Globals;
import org.igv.variant.Variant;

/**
 * A variant positioned in whole genome coordinates (kb, offset by the preceding chromosomes), for the whole genome
 * view.  Everything else is delegated to the wrapped variant, {@link #mate}.
 */
public class WholeGenomeVariant extends MateVariant {

    private int start;
    private int end;

    public WholeGenomeVariant(int start, int end, Variant variant) {
        super(Globals.CHR_ALL, end, variant);
        this.start = start;
        this.end = Math.max(start + 1, end);
    }

    @Override
    public int getStart() {
        return start;
    }

    @Override
    public int getEnd() {
        return end;
    }
}
