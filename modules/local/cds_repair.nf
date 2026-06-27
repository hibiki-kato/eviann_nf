nextflow.enable.dsl = 2

// C3: CDS Repair & Read-through Fix (eviann.sh L808-862).
// External tool calls (gffread variants, makeblastdb, blastp, TransDecoder)
// are delegated to the shared processes in gffread_utils.nf /
// blast_utils.nf / transdecoder_utils.nf, called from main.nf. This file
// keeps only: the perl/eviann-script glue, and the one-off gffcompare call
// that has no other call site (so a shared wrapper would be overkill).

process EXTRACT_J_CLASS_IDS {
  // eviann.sh L810: transcript ids with class_code "j" (protein extends
  // past a matched transcript's boundary).
  label 'local_only'
  input:
    path protref_splicefiltered_annotated
  output:
    path "j_class_ids.txt", emit: ids
  script:
  """
  perl -F'\\t' -ane '{if(\$F[8]=~/transcript_id "(\\S+)"; (.+) cmp_ref "(\\S+)"; class_code "j";/){print "\$3\\n";}}' ${protref_splicefiltered_annotated} > j_class_ids.txt
  """
}

process EXTRACT_BEST_UNUSED_PROTEIN_GENE_IDS {
  // eviann.sh L811: gene ids already captured by best_unused_proteins.gff
  // get excluded from the "j" protein set to avoid double-counting.
  label 'local_only'
  input:
    path best_unused_proteins   // optional/may be empty
  output:
    path "best_unused_gene_ids.txt", emit: ids
  script:
  """
  perl -F'\\t' -ane '{if(\$F[8]=~/ID=(\\S+);geneID=/){print "\$1\\n";}}' ${best_unused_proteins} > best_unused_gene_ids.txt
  """
}

process TAG_J_PROTEINS_SOURCE {
  // eviann.sh L813: perl -F'\t' -ane '$F[1]="EviAnnP";...'
  label 'local_only'
  input:
    path j_proteins_idfiltered   // GFFREAD_FILTER_BY_IDS -> GFFREAD_EXCLUDE_BY_IDS chain output
  output:
    path "j_proteins.gtf", emit: j_proteins
  script:
  """
  perl -F'\\t' -ane '\$F[1]="EviAnnP";print join("\\t",@F)' ${j_proteins_idfiltered} > j_proteins.gtf
  """
}

process GFFCOMPARE_ALL_EVIDENCE {
  // eviann.sh L832: gffcompare -T -o protref.all -r palign.all.gff all.combined.gtf
  label 'bigmem'
  input:
    path palign_all
    path all_combined_gtf
  output:
    path "protref.all.annotated.gtf", emit: protref_all_annotated
  script:
  """
  ${params.tools.gffcompare} -T -o protref.all -r ${palign_all} ${all_combined_gtf}
  """
}

process FILTER_ALL_EVIDENCE_BY_CLASS_CODE {
  // eviann.sh L835-838: filter_by_class_code.pl (eviann's own script);
  // the trailing `gffread -F` is the shared GFFREAD_FORMAT process,
  // called from main.nf on this process's output.
  label 'local_only'
  input:
    path palign_all
    path protref_all_annotated
  output:
    path "protref.all.annotated.class.raw.gff", emit: raw
  script:
  """
  cat ${palign_all} | perl ${params.eviann_src}/filter_by_class_code.pl ${protref_all_annotated} > protref.all.annotated.class.raw.gff
  """
}

process CHECK_CDS {
  // eviann.sh L839-843: check_cds.pl (eviann's own 533-line script) splits
  // palign.all.gff CDSs into good/broken against the class-coded evidence.
  // Verified ARGV contract directly from check_cds.pl: ARGV[0]=prefix
  // (used to name its OWN output files, e.g. "$prefix.good_cds.fa.tmp" —
  // NOT a generic label), ARGV[1]=annotated class gff, ARGV[2]=genome
  // fasta (unconditional open), ARGV[3]=mito list (optional). Reads
  // palign_all from STDIN.
  label 'bigmem'
  input:
    path palign_all
    path protref_all_annotated_class
    path genome
    path mito_ctg_list
  output:
    path "good_cds.fa",    emit: good_cds
    path "broken_cds.fa",  emit: broken_cds
    path "broken_ref.txt", emit: broken_ref

  script:
  def prefix = genome.baseName
  """
  cat ${palign_all} | perl ${params.eviann_src}/check_cds.pl ${prefix} ${protref_all_annotated_class} ${genome} ${mito_ctg_list} \
    1>check_cds.out 2>&1

  mv ${prefix}.good_cds.fa.tmp good_cds.fa     2>/dev/null || true
  mv ${prefix}.broken_cds.fa.tmp broken_cds.fa 2>/dev/null || true
  mv ${prefix}.broken_ref.txt.tmp broken_ref.txt 2>/dev/null || true
  touch good_cds.fa broken_cds.fa broken_ref.txt
  """
}

process EXTRACT_BROKEN_REF_FAA {
  // eviann.sh L844-850: broken_ref.txt from CHECK_CDS is only an ID list
  // (its source protein IDs), not a fasta — ufasta.pl extract pulls the
  // actual sequences out of the protein evidence (+ u.cds.gff's translated
  // peptides, when present) before makeblastdb can use it. Missing this
  // step would feed an ID list to makeblastdb instead of sequences.
  label 'local_only'
  input:
    path broken_ref_ids
    path proteins_fasta
    path u_cds_gff       // optional; pass an empty file if C1 produced nothing
    path genome
  output:
    path "broken_ref.faa", emit: broken_ref_faa

  script:
  """
  if [ -s ${u_cds_gff} ]; then
    cat ${proteins_fasta} <(${params.tools.gffread} -y /dev/stdout -g ${genome} ${u_cds_gff}) \
      | perl ${params.eviann_src}/ufasta.pl extract -f ${broken_ref_ids} > broken_ref.faa.tmp
  else
    perl ${params.eviann_src}/ufasta.pl extract -f ${broken_ref_ids} < ${proteins_fasta} > broken_ref.faa.tmp
  fi
  mv broken_ref.faa.tmp broken_ref.faa
  """
}

process EXTRACT_FIXED_CDS {
  // eviann.sh L859-860: keep only the TransDecoder calls on broken_cds.fa
  // that (a) have a blastp hit against the reference's own proteins and
  // (b) are not internal ORFs.
  label 'local_only'
  input:
    path broken_cds_blastp
    path broken_cds_transdecoder_bed
  output:
    path "fixed_cds.txt", emit: fixed_cds

  script:
  """
  perl -F'\\t' -ane 'BEGIN{open(FILE,"${broken_cds_blastp}");while(\$line=<FILE>){@f=split(/\\t/,\$line);\$h{\$f[0]}=1;}}{if(\$F[3]=~/ID=(\\S+);GENE/){\$id=\$1;print "\$F[0] \$F[6] \$F[7]\\n" if(defined(\$h{\$id}) && \$#F>7 && not(\$F[3] =~ /ORF_type:internal/));}}' ${broken_cds_transdecoder_bed} > fixed_cds.txt.tmp
  mv fixed_cds.txt.tmp fixed_cds.txt
  """
}
