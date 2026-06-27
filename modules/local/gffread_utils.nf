nextflow.enable.dsl = 2

// gffread is called with many different flag combinations throughout
// eviann.sh. Each flavor gets its own single-purpose process here so it
// can be reused across stages instead of being re-inlined per module.

process GFFREAD_TLF {
  // gffread -F --tlf <in>  (transcript line format, full attrs)
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.tlf.gff", emit: tlf
  script:
  """
  ${params.tools.gffread} -F --tlf ${gff} > ${gff.baseName}.tlf.gff
  """
}

process GFFREAD_TLF_PLAIN {
  // gffread --tlf <in>  (no -F, used when full attrs not needed)
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.tlf.gff", emit: tlf
  script:
  """
  ${params.tools.gffread} --tlf ${gff} > ${gff.baseName}.tlf.gff
  """
}

process GFFREAD_FORMAT {
  // gffread -F <in>  (re-emit with full attrs, normalizes records)
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.formatted.gff", emit: formatted
  script:
  """
  ${params.tools.gffread} -F ${gff} > ${gff.baseName}.formatted.gff
  """
}

process GFFREAD_T {
  // gffread -T <in>  (GTF output)
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.gtf", emit: gtf
  script:
  """
  ${params.tools.gffread} -T ${gff} > ${gff.baseName}.gtf
  """
}

process GFFREAD_C {
  // gffread -C <in>  (coding-only, strips non-coding records)
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.coding.gff", emit: coding
  script:
  """
  ${params.tools.gffread} -C ${gff} > ${gff.baseName}.coding.gff
  """
}

process GFFREAD_CLUSTER {
  // eviann.sh uses plain `gffread --cluster-only` (no -g, no -V).
  // -V would silently drop mRNAs with in-frame stop codons before
  // detect_readthroughs.pl runs, diverging from eviann.sh behaviour.
  // IMPROVEMENT CANDIDATE (eviann.sh): adding -g/-V here would filter
  // malformed CDS models early and likely improve annotation quality.
  label 'local_only'
  input:
    path gff
  output:
    path "${gff.baseName}.clustered.gff", emit: clustered
  script:
  """
  ${params.tools.gffread} --cluster-only ${gff} > ${gff.baseName}.clustered.gff
  """
}

process GFFREAD_EXTRACT_TRANSCRIPT_FASTA {
  // gffread -g <genome> -w <out.fa> <in.gff>
  label 'local_only'
  input:
    path gff
    path genome
  output:
    path "${gff.baseName}.transcripts.fa", emit: fasta
  script:
  """
  ${params.tools.gffread} -g ${genome} -w ${gff.baseName}.transcripts.fa ${gff}
  """
}

process GFFREAD_FILTER_BY_IDS {
  // gffread --ids <id_list> <in>  (keep only listed ids)
  label 'local_only'
  input:
    path gff
    path id_list
  output:
    path "${gff.baseName}.idfiltered.gff", emit: filtered
  script:
  """
  ${params.tools.gffread} --ids ${id_list} ${gff} > ${gff.baseName}.idfiltered.gff
  """
}

process GFFREAD_EXCLUDE_BY_IDS {
  // gffread -T --nids <id_list> <in>  (drop listed ids, GTF output)
  label 'local_only'
  input:
    path gff
    path id_list
  output:
    path "${gff.baseName}.idexcluded.gtf", emit: filtered
  script:
  """
  ${params.tools.gffread} -T --nids ${id_list} ${gff} > ${gff.baseName}.idexcluded.gtf
  """
}

process GFFREAD_MERGE {
  // gffread <palign_fixed> <u_cds> > merged.gff, preserving eviann.sh order.
  label 'local_only'

  input:
    tuple path(palign_fixed_gff), path(u_cds_gff)

  output:
    path "merged.gff", emit: merged

  script:
  """
  ${params.tools.gffread} ${palign_fixed_gff} ${u_cds_gff} > merged.gff
  """
}


process GFFREAD_MERGE_T {
  // gffread -T <best_unused> <j_proteins> <abundance_filtered> > merged.gtf
  label 'local_only'

  input:
    tuple path(best_unused_gff), path(j_proteins_gtf), path(abundance_filtered_gtf)

  output:
    path "merged.gtf", emit: merged_t

  script:
  """
  ${params.tools.gffread} -T ${best_unused_gff} ${j_proteins_gtf} ${abundance_filtered_gtf} > merged.gtf
  """
}