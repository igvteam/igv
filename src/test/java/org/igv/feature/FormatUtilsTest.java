package org.igv.feature;

import org.junit.Test;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;

import static org.junit.Assert.assertEquals;

public class FormatUtilsTest {

    @Test
    public void nullOrEmptyMapLeavesBufferUnchanged() {
        StringBuffer buf = new StringBuffer("prefix");
        FormatUtils.printAttributes(null, buf, 10);
        FormatUtils.printAttributes(Collections.emptyMap(), buf, 10);
        assertEquals("prefix", buf.toString());
    }

    @Test
    public void formatsStandardAttributesSkipsUnderscoreAndLinksHttps() {
        Map<String, String> attrs = new LinkedHashMap<>();
        attrs.put("_internal", "hidden");
        attrs.put("Name", "TP53");
        attrs.put("URL", "https://example.org/gene?id=1");

        StringBuffer buf = new StringBuffer("hdr");
        FormatUtils.printAttributes(attrs, buf, 100);
        assertEquals(
                "hdr<br><b>Name</b>:&nbsp;TP53<br/><b>URL</b>:&nbsp;<a href='https://example.org/gene?id=1'>https://example.org/gene?id=1</a><br/>",
                buf.toString());
    }

    @Test
    public void wrapsAt200CharBoundaryAndTruncatesOver1000Chars() {
        String s199 = "a".repeat(199);
        String s200 = "b".repeat(200);
        String s201 = "c".repeat(200) + "X";
        String s1005 = "d".repeat(1005);

        StringBuffer buf = new StringBuffer();
        FormatUtils.printAttributes(Map.of("k", s199), buf, 100);
        assertEquals("<br><b>k</b>:&nbsp;" + s199 + "<br/>", buf.toString());

        buf.setLength(0);
        FormatUtils.printAttributes(Map.of("k", s200), buf, 100);
        assertEquals("<br><b>k</b>:&nbsp;" + s200 + "<br/><br/>", buf.toString());

        buf.setLength(0);
        FormatUtils.printAttributes(Map.of("k", s201), buf, 100);
        assertEquals("<br><b>k</b>:&nbsp;" + "c".repeat(200) + "<br/>X<br/>", buf.toString());

        buf.setLength(0);
        FormatUtils.printAttributes(Map.of("k", s1005), buf, 100);
        String chunk = "d".repeat(200);
        assertEquals(
                "<br><b>k</b>:&nbsp;" + chunk + "<br/>" + chunk + "<br/>" + chunk + "<br/>" + chunk + "<br/>" + chunk + "<br/>...<br/>",
                buf.toString());
    }

    @Test
    public void respectsMaxLimit() {
        Map<String, String> attrs = new LinkedHashMap<>();
        attrs.put("a", "1");
        attrs.put("b", "2");
        attrs.put("c", "3");

        StringBuffer buf = new StringBuffer();
        FormatUtils.printAttributes(attrs, buf, 3);
        assertEquals("<br><b>a</b>:&nbsp;1<br/><b>b</b>:&nbsp;2<br/>...", buf.toString());
    }
}
