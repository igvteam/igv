package org.igv.feature;

import java.util.Map;

public class FormatUtils {

    private static final int MAX_CHARS_PER_LINE = 200;
    private static final int MAX_VALUE_LENGTH = 1000;   // longer values are shortened with "..."

    public static void printAttributes(Map<String, String> map, StringBuffer buffer, int max) {

        if (map == null || map.isEmpty()) return;

        int count = 0;
        buffer.append("<br>");
        for (Map.Entry<String, String> entry : map.entrySet()) {

            if(entry.getKey().startsWith("_")) continue;

            String value = entry.getValue();

            buffer.append("<b>").append(entry.getKey()).append("</b>");
            buffer.append(":&nbsp;");
            if (value.startsWith("https://")) {
                buffer.append("<a href='").append(value).append("'>").append(value).append("</a>");
            } else {
                if (value.length() > MAX_VALUE_LENGTH) {
                    value = value.substring(0, MAX_VALUE_LENGTH) + "...";
                }
                appendLineWrapped(buffer, value, MAX_CHARS_PER_LINE);
            }

            buffer.append("<br/>");
            count++;

            if (++count > max) {
                buffer.append("...");
                break;
            }

        }
    }

    // Append directly to buffer to avoid intermediate String concatenations per wrapped line
    private static void appendLineWrapped(StringBuffer buffer, String input, int maxCharsPerLine) {
        int lines = input.length() / maxCharsPerLine + 1;
        buffer.append(input, 0, Math.min(maxCharsPerLine, input.length()));
        for (int lineNum = 1; lineNum < lines; lineNum++) {
            int start = lineNum * maxCharsPerLine;
            int end = Math.min(start + maxCharsPerLine, input.length());
            buffer.append("<br/>").append(input, start, end);
        }
    }

}
