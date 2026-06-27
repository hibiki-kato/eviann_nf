nextflow.enable.dsl = 2

// A3: Protein Alignment. The final gffread -F normalization step is the
// shared GFFREAD_FORMAT process (modules/gffread_utils.nf), called from
// main.nf so it isn't duplicated here.

process CONVERT_MINIPROT_GFF {
  // eviann.sh L481: convert_miniprot_gff.pl normalizes miniprot's GFF to
  // the exonerate-like format the rest of EviAnn expects.
  label 'local_only'
  input:
    path palign
  output:
    path "palign.uniq.gff", emit: palign_uniq

  script:
  """
  cat ${palign} | perl ${params.eviann_src}/convert_miniprot_gff.pl > palign.uniq.gff
  """
}
