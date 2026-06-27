nextflow.enable.dsl = 2

// B3: Protein-Matched Transcript Filter
// eviann.sh L713-718: re-compare B1's spliceFiltered.gtf against the
// protein alignment, then keep only transcripts whose intron chain matches
// a protein (filter_by_class_code.pl) and that are the best-expressed
// isoform at their locus (filter_by_local_abundance.pl).

process GFFCOMPARE_SPLICEFILTERED {
  label 'bigmem'
  input:
    path splice_filtered   // B1 output
    path palign_fixed      // A3 output
  output:
    path "protref.spliceFiltered.annotated.gtf", emit: protref_splicefiltered

  script:
  """
  ${params.tools.gffcompare} -T -o protref.spliceFiltered -r ${palign_fixed} ${splice_filtered}
  """
}

process FILTER_PROTEIN_MATCHED {
  label 'bigmem'
  input:
    path palign_fixed
    path protref_splicefiltered
    path k_gff   // 1st-pass combine k.gff, abundance reference
  output:
    path "transcripts_to_keep.txt", emit: transcripts_to_keep

  script:
  """
  cat ${palign_fixed} | \
    perl ${params.eviann_src}/filter_by_class_code.pl ${protref_splicefiltered} | \
    perl ${params.eviann_src}/filter_by_local_abundance.pl ${k_gff} \
    1> transcripts_to_keep.txt.tmp 2>/dev/null
  mv transcripts_to_keep.txt.tmp transcripts_to_keep.txt
  """
}
