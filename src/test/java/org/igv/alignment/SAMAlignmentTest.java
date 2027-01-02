package org.igv.alignment;

import htsjdk.samtools.*;
import org.junit.Test;

import java.awt.Color;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

import static org.junit.Assert.*;

public class SAMAlignmentTest {

    private static class CountingSAMRecord extends SAMRecord {
        final AtomicInteger attributeLookups = new AtomicInteger();

        CountingSAMRecord(SAMFileHeader header) {
            super(header);
        }

        @Override
        public Object getAttribute(String tag) {
            attributeLookups.incrementAndGet();
            return super.getAttribute(tag);
        }

        @Override
        public Object getAttribute(SAMTag tag) {
            attributeLookups.incrementAndGet();
            return super.getAttribute(tag);
        }
    }

    private static SAMFileHeader headerWithReadGroup() {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1_000_000));
        SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
        rg.setSample("SAMPLE1");
        rg.setLibrary("LIB1");
        header.addReadGroup(rg);
        return header;
    }

    private static CountingSAMRecord createRecord(SAMFileHeader header) {
        CountingSAMRecord record = new CountingSAMRecord(header);
        record.setReadName("read1");
        record.setReferenceName("chr1");
        record.setAlignmentStart(100);
        record.setCigarString("50M");
        record.setReadString("A".repeat(50));
        record.setBaseQualityString("I".repeat(50));
        return record;
    }

    @Test
    public void testConstructorDefersRgAndYcTagLookups() {
        CountingSAMRecord record = createRecord(headerWithReadGroup());
        record.setAttribute("RG", "rg1");
        record.setAttribute("YC", "255,0,0");

        SAMAlignment alignment = new SAMAlignment(record);
        assertEquals(0, record.attributeLookups.get());

        assertEquals("rg1", alignment.getReadGroup());
        assertEquals("SAMPLE1", alignment.getSample());
        assertEquals("LIB1", alignment.getLibrary());
        assertEquals(1, record.attributeLookups.get());

        assertEquals(new Color(255, 0, 0), alignment.getYcColor());
        assertEquals(new Color(255, 0, 0), alignment.getYcColor());
        assertEquals(2, record.attributeLookups.get());
    }

    @Test
    public void testMissingRgAndYcTagsCached() {
        CountingSAMRecord record = createRecord(headerWithReadGroup());
        SAMAlignment alignment = new SAMAlignment(record);

        assertNull(alignment.getReadGroup());
        assertNull(alignment.getSample());
        assertNull(alignment.getLibrary());
        assertEquals(1, record.attributeLookups.get());

        assertNull(alignment.getYcColor());
        assertNull(alignment.getYcColor());
        assertEquals(2, record.attributeLookups.get());
    }

    @Test
    public void testEmptyHeaderReadGroupsSkipsRgTagLookup() {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 1_000_000));
        CountingSAMRecord record = createRecord(header);
        record.setAttribute("RG", "rg1");

        SAMAlignment alignment = new SAMAlignment(record);
        assertNull(alignment.getLibrary());
        assertNull(alignment.getReadGroup());
        assertNull(alignment.getSample());
        assertEquals(0, record.attributeLookups.get());
    }

    @Test
    public void testInvalidYcTagReturnsNullAndCaches() {
        CountingSAMRecord record = createRecord(headerWithReadGroup());
        record.setAttribute("YC", "999,0,0");

        SAMAlignment alignment = new SAMAlignment(record);
        assertNull(alignment.getYcColor());
        assertNull(alignment.getYcColor());
        assertEquals(1, record.attributeLookups.get());
    }

    @Test
    public void testConcurrentLazyResolutionOnBinaryBamRecord() throws Exception {
        SAMFileHeader header = headerWithReadGroup();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        SAMRecord src = new SAMRecord(header);
        src.setReadName("bam_read");
        src.setReferenceName("chr1");
        src.setAlignmentStart(100);
        src.setCigarString("50M");
        src.setReadString("A".repeat(50));
        src.setBaseQualityString("I".repeat(50));
        src.setAttribute("RG", "rg1");
        src.setAttribute("YC", "10,20,30");
        src.setAttribute("NM", 0);

        ByteArrayOutputStream baos = new ByteArrayOutputStream();
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, baos)) {
            writer.addAlignment(src);
        }

        SAMRecord bamRecord;
        try (SamReader reader = SamReaderFactory.makeDefault()
                .open(SamInputResource.of(new ByteArrayInputStream(baos.toByteArray())))) {
            bamRecord = reader.iterator().next();
        }

        SAMAlignment alignment = new SAMAlignment(bamRecord);
        int threads = 8;
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        try {
            CountDownLatch start = new CountDownLatch(1);
            List<Future<?>> futures = new ArrayList<>(threads);
            for (int i = 0; i < threads; i++) {
                final int idx = i;
                futures.add(pool.submit(() -> {
                    start.await();
                    if (idx % 2 == 0) {
                        assertEquals("rg1", alignment.getReadGroup());
                        assertEquals("SAMPLE1", alignment.getSample());
                        assertEquals("LIB1", alignment.getLibrary());
                    } else {
                        assertEquals(new Color(10, 20, 30), alignment.getYcColor());
                    }
                    return null;
                }));
            }
            start.countDown();
            for (Future<?> f : futures) {
                f.get();
            }
        } finally {
            pool.shutdownNow();
        }
    }
}
