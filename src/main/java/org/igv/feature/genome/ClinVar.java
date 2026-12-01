package org.igv.feature.genome;

import org.igv.util.HttpUtils;
import org.json.JSONObject;

public class ClinVar {

    public static String getClinVarURL(String hgvsNotation) {
        try {
            String encodedHgvs = java.net.URLEncoder.encode(hgvsNotation, java.nio.charset.StandardCharsets.UTF_8);
            String esearchUrl = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" +
                    "db=clinvar&term=" + encodedHgvs + "&retmode=json";

            // Parse JSON response to get the first ClinVar accession
            String body = HttpUtils.getInstance().getContentsAsString(HttpUtils.createURL(esearchUrl));

            JSONObject json = new JSONObject(body);
            JSONObject esearchResult = json.getJSONObject("esearchresult");
            if (esearchResult.getInt("count") > 0) {
                String uid = esearchResult.getJSONArray("idlist").getString(0);
                return "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + uid  + "/";
            } else {
                return null;
            }

        } catch (Exception e) {
            return null;
        }
    }
}
