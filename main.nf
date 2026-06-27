nextflow.enable.dsl = 2

// EviAnn, decomposed into Nextflow processes that call the unmodified
// EviAnn fork's own perl/shell tools (params.eviann_src). Every external
// binary (hisat2, stringtie, minimap2, samtools, miniprot, gffread,
// gffcompare, blast, TransDecoder) gets its own process; gffread/blast/
// TransDecoder, which are called many times with different flags, are
// shared single-purpose processes in modules/gffread_utils.nf,
// modules/blast_utils.nf and modules/transdecoder_utils.nf so the same
// invocation pattern isn't re-inlined per stage.
//
// STATUS: Stage 1 + Stage 2 are wired with original-compatible defaults,
// persistent Markov/CNN training examples, transcript cleanup, and readthrough
// trimming. Stage 3 and finalization now use explicit empty-file fallbacks so
// valid no-result branches do not stall the DAG, but the full workflow still
// needs a real dry run before claiming behavioral equivalence to eviann.sh.

include { COMPUTE_MAX_INTRON; DEDUPLICATE_PROTEINS }      from './modules/local/evidence_prep.nf'
include { CONVERT_MINIPROT_GFF }                             from './modules/local/protein_alignment.nf'
include { REASSIGN_LOCI; LABEL_PSEUDOGENES_AND_EXPORT_FASTA } from './modules/local/finalize.nf'
include { HISAT2_BUILD }   from './modules/nf-core/hisat2/build/main.nf'
include { HISAT2_MAP_PAIRED; HISAT2_MAP_SINGLE; MINIMAP2_MAP;
          STRINGTIE_ASSEMBLE_RNA; STRINGTIE_ASSEMBLE_ISO;
          MERGE_TISSUE_GTFS; JUNCTION_COUNTS }               from './modules/local/rna_alignment.nf'

// ---- vendored nf-core modules (modularized tool calls) ----
include { MINIPROT_ALIGN } from './modules/nf-core/miniprot/align/main.nf'
include { CLEAN_TRANSCRIPT_ORIENTATION_AND_OVERLAPS }       from './modules/local/transcript_cleanup.nf'
include { GFFCOMPARE_RNA_PROTEIN; FILTER_PALIGN_BY_CLASS_CODE } from './modules/local/intron_chain_match.nf'
include { EXTRACT_POSITIVE_INTRONS; EXTRACT_NEGATIVE_INTRONS;
          TRAIN_CNN_MODELS; BUILD_PWM_POSITIVE; BUILD_PWM_NEGATIVE; SCORE_TRANSCRIPTS } from './modules/local/ml_training.nf'
include { DERIVE_UTRS_AND_CDS_FROM_K; TRIM_READTHROUGH_EXONS_FOR_SCORE;
          BUILD_RELIABLE_TRANSCRIPTS_LIST; FILTER_BY_SCORE } from './modules/local/rna_filter.nf'
include { GFFCOMPARE_SPLICEFILTERED; FILTER_PROTEIN_MATCHED } from './modules/local/protein_filter.nf'
include { COMBINE_FIRST_PASS; COMBINE_SECOND_PASS; REFORMAT_K_GFF_FOR_CLUSTERING;
          COMBINE_FINAL_PASS; BUILD_NAMES_TABLE;
          DETECT_READTHROUGHS as DETECT_READTHROUGHS_K }     from './modules/local/combine.nf'
include { SCORE_UNUSED_PROTEINS; FILTER_UNUSED_PROTEINS_BY_SCORE;
          DETECT_UNUSED_PROTEIN_READTHROUGHS;
          FILTER_UNUSED_PROTEINS_FINAL }                     from './modules/local/protein_only_filter.nf'
include { FILTER_NONINTERNAL_ORFS; ADD_CDS_TO_UGFF; RENAME_MRNA_TO_GENE } from './modules/local/orf_detection.nf'
include { EXTRACT_J_CLASS_IDS; EXTRACT_BEST_UNUSED_PROTEIN_GENE_IDS;
          TAG_J_PROTEINS_SOURCE; GFFCOMPARE_ALL_EVIDENCE;
          FILTER_ALL_EVIDENCE_BY_CLASS_CODE; CHECK_CDS;
          EXTRACT_BROKEN_REF_FAA; EXTRACT_FIXED_CDS }       from './modules/local/cds_repair.nf'
include { GFFREAD_TLF; GFFREAD_TLF_PLAIN; GFFREAD_T; GFFREAD_C;
          GFFREAD_EXTRACT_TRANSCRIPT_FASTA;
          GFFREAD_MERGE; GFFREAD_MERGE_T;
          GFFREAD_FORMAT as GFFREAD_FORMAT_PALIGN;
          GFFREAD_FORMAT as GFFREAD_FORMAT_C1ANNOT;
          GFFREAD_FORMAT as GFFREAD_FORMAT_MERGEDGTF;
          GFFREAD_FORMAT as GFFREAD_FORMAT_C2ANNOT;
          GFFREAD_FORMAT as GFFREAD_FORMAT_ALLCLASS;
          GFFREAD_CLUSTER as GFFREAD_CLUSTER_K;
          GFFREAD_FILTER_BY_IDS as GFFREAD_FILTER_BY_IDS_KEEP;
          GFFREAD_FILTER_BY_IDS as GFFREAD_FILTER_BY_IDS_JCLASS;
          GFFREAD_EXCLUDE_BY_IDS as GFFREAD_EXCLUDE_BY_IDS_ABUND;
          GFFREAD_EXCLUDE_BY_IDS as GFFREAD_EXCLUDE_BY_IDS_JPROT }  from './modules/local/gffread_utils.nf'
include { MAKEBLASTDB_PROT as MAKEBLASTDB_PROT_ORF;
          MAKEBLASTDB_PROT as MAKEBLASTDB_PROT_BROKEN;
          BLASTP as BLASTP_ORF;
          BLASTP as BLASTP_BROKEN }                          from './modules/local/blast_utils.nf'
include { TRANSDECODER_LONGORFS as TRANSDECODER_LONGORFS_ORF;
          TRANSDECODER_LONGORFS as TRANSDECODER_LONGORFS_BROKEN;
          TRANSDECODER_PREDICT as TRANSDECODER_PREDICT_ORF;
          TRANSDECODER_PREDICT as TRANSDECODER_PREDICT_BROKEN } from './modules/local/transdecoder_utils.nf'


// Accept either native Nextflow lists or simple whitespace manifests. This keeps
// params human-editable while preserving eviann.sh row-order tissue naming.
def manifestRows(value) {
  if (value == null) {
    return []
  }
  if (value instanceof List) {
    return value
  }
  def path = value.toString()
  if (!path.trim()) {
    return []
  }

  def rows = []
  new File(path).eachLine { line ->
    def t = line.trim()
    if (t && !t.startsWith('#')) {
      rows.add(t.split(/\s+/) as List)
    }
  }
  return rows
}

def pairedEvidence(value) {
  if (value instanceof List) {
    return value
  }
  def rows = []
  def n = 1
  manifestRows(value).each { cols ->
    if (cols.size() >= 2) {
      rows.add(["tissue${n}", [cols[0], cols[1]]])
      n = n + 1
    }
  }
  return rows
}

def singleEvidence(value) {
  if (value instanceof List) {
    return value
  }
  def rows = []
  def n = 1
  manifestRows(value).each { cols ->
    if (cols.size() >= 1) {
      rows.add(["tissue${n}", cols[0]])
      n = n + 1
    }
  }
  return rows
}

def isoEvidence(value) {
  if (value instanceof List) {
    return value
  }
  def rows = []
  def n = 1
  manifestRows(value).each { cols ->
    if (cols.size() >= 1) {
      rows.add(["tissue${n}", cols[0]])
      n = n + 1
    }
  }
  return rows
}

workflow {
  genome        = file(params.genome, checkIfExists: true)
  genome_prefix = genome.baseName
  protein_inputs = Channel.fromPath(params.proteins, checkIfExists: true).collect()
  mito_ctg_list  = file(params.mito_ctg_list, checkIfExists: true)

  // ---- Stage 0: Generic EviAnn Defaults ----
  max_intron = COMPUTE_MAX_INTRON(genome, params.max_intron, params.ploidy)
  proteins   = DEDUPLICATE_PROTEINS(protein_inputs)

  // eviann derives these from file contents at runtime; nf-core modules take
  // static ext.args, so we surface them as channel/meta values here instead.
  max_intron_val = max_intron.max_intron.map { it.text.trim() }.first()
  miniprot_kmer  = params.miniprot_kmer ?: (genome.size() > 1_000_000_000 ? 6 : 5)

  // ---- Stage 1: Evidence Alignment ----
  hisat2_index = HISAT2_BUILD([ [id: genome_prefix], genome ],
                             [ [id: genome_prefix], [] ],
                             [ [id: genome_prefix], [] ])
  idxdir = hisat2_index.index.map { meta, d -> d }.first()

  paired_in = Channel.fromList(pairedEvidence(params.rnaseq_paired)).map { s, r -> tuple(s, [file(r[0]), file(r[1])]) }
  single_in = Channel.fromList(singleEvidence(params.rnaseq_single)).map { s, r -> tuple(s, file(r)) }
  iso_in    = Channel.fromList(isoEvidence(params.isoseq)).map { s, r -> tuple(s, file(r)) }

  paired_bam = HISAT2_MAP_PAIRED(idxdir, paired_in, max_intron.max_intron)
  single_bam = HISAT2_MAP_SINGLE(idxdir, single_in, max_intron.max_intron)
  iso_bam    = MINIMAP2_MAP(genome, iso_in, max_intron.max_intron, 'splice:hq')

  rna_tissue_gtf = STRINGTIE_ASSEMBLE_RNA(paired_bam.bam.mix(single_bam.bam), params.min_tpm)
  iso_tissue_gtf = STRINGTIE_ASSEMBLE_ISO(iso_bam.bam)

  tissue_gtfs = rna_tissue_gtf.tissue_gtf.mix(iso_tissue_gtf.tissue_gtf).collect()
  sorted_bams = paired_bam.bam.mix(single_bam.bam, iso_bam.bam).map { s, b -> b }.collect()

  merged   = MERGE_TISSUE_GTFS(tissue_gtfs, genome_prefix)
  junc_bed = JUNCTION_COUNTS(genome, sorted_bams)

  miniprot_pep = proteins.proteins_uniq
      .combine(max_intron_val)
      .map { faa, mi -> tuple([id: genome_prefix, kmer: miniprot_kmer, max_intron: mi], faa) }
  palign_raw  = MINIPROT_ALIGN(miniprot_pep, [ [id: genome_prefix], genome ])
  palign_uniq = CONVERT_MINIPROT_GFF(palign_raw.gff.map { meta, g -> g })
  palign_fixed = GFFREAD_FORMAT_PALIGN(palign_uniq.palign_uniq)

  cleaned_transcripts = CLEAN_TRANSCRIPT_ORIENTATION_AND_OVERLAPS(merged.merged_gtf, palign_fixed.formatted, genome_prefix)
  a2 = GFFCOMPARE_RNA_PROTEIN(cleaned_transcripts.cleaned_gtf, palign_fixed.formatted)

  // 1st-pass combine: only needed to obtain k.gff as B2's positive-training source
  c1_annotated_raw = FILTER_PALIGN_BY_CLASS_CODE(palign_fixed.formatted, a2.protref_annotated)
  c1_annotated     = GFFREAD_FORMAT_C1ANNOT(c1_annotated_raw.classfiltered)
  combine1 = COMBINE_FIRST_PASS(palign_fixed.formatted, c1_annotated.formatted, genome, genome_prefix, mito_ctg_list)
  first_pass_refs = DERIVE_UTRS_AND_CDS_FROM_K(combine1.k_gff)

  // ---- Stage 2: ML Training & Evidence Filtering ----
  k_gff_tlf      = GFFREAD_TLF(combine1.k_gff)
  pos            = EXTRACT_POSITIVE_INTRONS(k_gff_tlf.tlf)
  merged_gtf_tlf = GFFREAD_TLF_PLAIN(cleaned_transcripts.cleaned_gtf)
  neg            = EXTRACT_NEGATIVE_INTRONS(merged_gtf_tlf.tlf, junc_bed.junc_bed)
  cnn_models     = TRAIN_CNN_MODELS(
    genome,
    pos.positive_introns,
    neg.negative_introns,
    params.cnn_upstream_bases,
    params.cnn_downstream_bases,
    params.cnn_epochs,
    params.cnn_batch_size,
    params.cnn_learning_rate,
    params.cnn_device,
  )

  pwm_pos = BUILD_PWM_POSITIVE(genome, pos.positive_introns, params.exon_bases)
  pwm_neg = BUILD_PWM_NEGATIVE(genome, neg.negative_introns, params.exon_bases)

  merged_formatted = GFFREAD_FORMAT_MERGEDGTF(cleaned_transcripts.cleaned_gtf)
  scores   = SCORE_TRANSCRIPTS(merged_formatted.formatted, genome, cnn_models.model_dir, cnn_models.model_manifest)
  reliable = BUILD_RELIABLE_TRANSCRIPTS_LIST(a2.protref_annotated)

  score_input = TRIM_READTHROUGH_EXONS_FOR_SCORE(cleaned_transcripts.cleaned_gtf, palign_fixed.formatted, first_pass_refs.utrs_gff, first_pass_refs.cds_gff, genome_prefix)
  b1_raw = FILTER_BY_SCORE(score_input.score_input_tlf, scores.scores, pos.num_introns, reliable.reliable_list, genome_prefix)
  b1     = GFFREAD_T(b1_raw.splice_filtered_raw)

  b3a = GFFCOMPARE_SPLICEFILTERED(b1.gtf, palign_fixed.formatted)
  b3  = FILTER_PROTEIN_MATCHED(palign_fixed.formatted, b3a.protref_splicefiltered, combine1.k_gff)

  // ---- Stage 3: Gene Model Assembly (draft — see STATUS note above) ----
  c2_annotated = GFFREAD_FORMAT_C2ANNOT(b3a.protref_splicefiltered)
  combine2 = COMBINE_SECOND_PASS(palign_fixed.formatted, c2_annotated.formatted, genome, pwm_pos.coding_pwm, genome_prefix, mito_ctg_list)

  // -- abundance-filtered RNA evidence (readthrough-trimmed) --
  k_for_cluster = REFORMAT_K_GFF_FOR_CLUSTERING(combine2.k_gff)
  clustered_k   = GFFREAD_CLUSTER_K(k_for_cluster.reformatted)
  readthroughs  = DETECT_READTHROUGHS_K(clustered_k.clustered)

  keep_filtered  = GFFREAD_FILTER_BY_IDS_KEEP(b1.gtf, b3.transcripts_to_keep)
  abundance_filt = GFFREAD_EXCLUDE_BY_IDS_ABUND(keep_filtered.filtered, readthroughs.readthroughs)

  // -- protein-only loci, WAM-validated --
  unused_scores   = SCORE_UNUSED_PROTEINS(combine2.unused_proteins_gff, genome, cnn_models.model_dir, cnn_models.model_manifest)
  unused_filtered = FILTER_UNUSED_PROTEINS_BY_SCORE(combine2.unused_proteins_gff, unused_scores.scores, pos.num_introns, b1_raw.wam_threshold, params.wam_threshold ?: '')
  readthrough_proteins = DETECT_UNUSED_PROTEIN_READTHROUGHS(unused_filtered.splice_filtered, genome)
  best_unused = FILTER_UNUSED_PROTEINS_FINAL(unused_filtered.splice_filtered, readthrough_proteins.readthroughs, genome, combine2.k_gff, mito_ctg_list)

  // -- novel ORFs on RNA-only loci (no protein match at all) --
  lncrna_fa  = GFFREAD_EXTRACT_TRANSCRIPT_FASTA(combine2.u_gff, genome)
  longorfs   = TRANSDECODER_LONGORFS_ORF(lncrna_fa.fasta, params.min_orf)
  orf_db     = MAKEBLASTDB_PROT_ORF(proteins.proteins_uniq, 'eviann_proteins_db')
  orf_blastp = BLASTP_ORF(longorfs.longest_orfs_pep, orf_db.db, 'eviann_proteins_db')
  orf_predict = TRANSDECODER_PREDICT_ORF(lncrna_fa.fasta, longorfs.longorfs_dir, orf_blastp.hits)

  noninternal       = FILTER_NONINTERNAL_ORFS(orf_predict.gff3)
  u_cds_unformatted = ADD_CDS_TO_UGFF(noninternal.noninternal, combine2.u_gff)
  u_cds_coding      = GFFREAD_C(u_cds_unformatted.u_cds_unformatted)
  u_cds             = RENAME_MRNA_TO_GENE(u_cds_coding.coding)

  // -- assemble all evidence: RNA (abundance-filtered) + protein-only (WAM) + novel ORFs --
  j_ids                = EXTRACT_J_CLASS_IDS(b3a.protref_splicefiltered)
  j_id_filtered        = GFFREAD_FILTER_BY_IDS_JCLASS(palign_fixed.formatted, j_ids.ids)
  best_unused_gene_ids = EXTRACT_BEST_UNUSED_PROTEIN_GENE_IDS(best_unused.best_unused_proteins)
  j_excluded           = GFFREAD_EXCLUDE_BY_IDS_JPROT(j_id_filtered.filtered, best_unused_gene_ids.ids)
  j_proteins           = TAG_J_PROTEINS_SOURCE(j_excluded.filtered)

  all_combined = GFFREAD_MERGE_T(
    best_unused.best_unused_proteins
        .combine(j_proteins.j_proteins)
        .combine(abundance_filt.filtered)
        .map { best_unused_gff, j_proteins_gtf, abundance_filtered_gtf ->
            tuple(best_unused_gff, j_proteins_gtf, abundance_filtered_gtf)
        }
    )
  palign_all = GFFREAD_MERGE(
    palign_fixed.formatted
        .combine(u_cds.u_cds_gff)
        .map { palign_fixed_gff, u_cds_gff ->
            tuple(palign_fixed_gff, u_cds_gff)
        }
  )

  gffcompare_all     = GFFCOMPARE_ALL_EVIDENCE(palign_all.merged, all_combined.merged_t)
  class_filtered_raw = FILTER_ALL_EVIDENCE_BY_CLASS_CODE(palign_all.merged, gffcompare_all.protref_all_annotated)
  protref_all_class  = GFFREAD_FORMAT_ALLCLASS(class_filtered_raw.raw)

  // -- check/repair CDS, then final combine pass --
  checked = CHECK_CDS(palign_all.merged, protref_all_class.formatted, genome, mito_ctg_list)

  // broken_ref.txt from CHECK_CDS is an id list, not a fasta — extract
  // sequences before blastdb can use it (eviann.sh L844-850).
  broken_ref_faa  = EXTRACT_BROKEN_REF_FAA(checked.broken_ref, proteins.proteins_uniq, u_cds.u_cds_gff, genome)
  broken_db       = MAKEBLASTDB_PROT_BROKEN(broken_ref_faa.broken_ref_faa, 'broken_ref_db')
  broken_blastp   = BLASTP_BROKEN(checked.broken_cds, broken_db.db, 'broken_ref_db')
  broken_longorfs = TRANSDECODER_LONGORFS_BROKEN(checked.broken_cds, params.min_orf)
  broken_predict  = TRANSDECODER_PREDICT_BROKEN(checked.broken_cds, broken_longorfs.longorfs_dir, broken_blastp.hits)
  fixed_cds       = EXTRACT_FIXED_CDS(broken_blastp.hits, broken_predict.bed)

  names_table = BUILD_NAMES_TABLE(all_combined.merged_t)

  // eviann.sh's final-pass --proteins is $PROTEINFILE, which by this point
  // may have been reassigned to a deduped PROTEIN.all/PROTEIN.cds set
  // (L509/525) we haven't modularized. Approximated here with the raw
  // input protein evidence fasta — acceptable since this arg is only used
  // for functional-annotation notes (combine_gene_protein_gff.pl
  // L337-351), not gene-model structure.
  final_models = COMBINE_FINAL_PASS(
    palign_all.merged, protref_all_class.formatted, genome, fixed_cds.fixed_cds,
    pwm_pos.coding_pwm, genome_prefix, params.lncrna_tpm, params.partial ? 1 : 0,
    mito_ctg_list, names_table.names_table, params.uniprot ? file(params.uniprot) : proteins.proteins_uniq
  )

  final_loci = REASSIGN_LOCI(final_models.k_gff, final_models.u_gff, genome_prefix)
  final_export = LABEL_PSEUDOGENES_AND_EXPORT_FASTA(final_loci.gff, genome, genome_prefix)

  final_export.pseudo_label_gff.view { "Final annotation: $it" }
}
