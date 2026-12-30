include { merge_and_publish_tsv } from '../modules/local/common'
include { cat_tags_by_chrom } from '../modules/local/common'

process generate_whitelist{
    label "singlecell"
    cpus 4
    memory "4 GB"
    publishDir "${params.out_dir}/${meta.alias}",
                mode: 'copy',
                pattern: "*whitelist.tsv"
    input:
        tuple val(meta),
              path("barcodes/?_barcode.tsv")
    output:
        tuple val(meta),
              path("${meta.alias}.whitelist.tsv"),
              emit: whitelist
        path "high_qual_bc_counts.tsv",
              emit: hq_counts
        tuple val(meta),
              path("shortlist_summary.tsv"),
              emit: shortlist_summary
    // TODO: change this to take precomputed, filtered counts from extract_barcodes
    script:
    // It doesn't make sense to do cell count thresholding of the shortlist for visium data.
    // A visium barcode is a tissue coordinate not a cell.
    def no_thresholding_opt = meta.kit.split(':')[0] == 'visium' ? '--no_cell_filter' : ""
    def exp_cells_opt = meta.kit.split(':')[0] != 'visium' ? "--exp_cells ${meta['expected_cells']}" : ""
    def method_opt = params.estimate_cell_count ? "--method quantile" : "--method fixed"
    """
    workflow-glue create_shortlist \
        barcodes "${meta.alias}.whitelist.tsv" shortlist_summary.tsv "${meta.alias}" \
        --counts \
        ${method_opt} \
        ${exp_cells_opt} \
        --counts_out "high_qual_bc_counts.tsv" \
        --threads ${task.cpus} \
        ${no_thresholding_opt}
    """
}


process assign_barcodes{
    label "singlecell"
    cpus 1
    memory "2 GB"
    input:
         tuple val(meta),
               path("whitelist.tsv"),
               path("extract_barcodes.tsv.zst")
    output:
        tuple val(meta),
              path("bc_assign_counts.tsv"),
              emit: chrom_assigned_barcode_counts
        tuple val(meta),
              path("extract_barcodes_with_bc.tsv.zst"),
              emit: tags
        tuple val(meta),
              path("summary.tsv"),
              emit: summary
    script:
    """
    workflow-glue assign_barcodes \
        whitelist.tsv extract_barcodes.tsv.zst \
        extract_barcodes_with_bc.tsv.zst bc_assign_counts.tsv summary.tsv \
        --max_ed ${params.barcode_max_ed} \
        --min_ed_diff ${params.barcode_min_ed_diff} \
        --use_kmer_index
    """
}



process split_counts_by_ocm {
    // Split high quality barcode counts by OCM barcode set
    label "singlecell"
    cpus 1
    memory "4 GB"
    input:
        tuple val(meta),
              path("barcodes/?_barcode.tsv")
        path "bc_longlist_dir"
    output:
        tuple val(meta),
              path("ob_counts/*.tsv"),
              emit: counts
    script:
    """
    workflow-glue split_by_ocm counts \
        bc_longlist_dir/${meta['bc_long_list']} ob_counts barcodes
    """
}


process merge_ocm_whitelists {
    // Combine the cell barcode whitelists of all OCM barcode sets of a pool
    label "wf_common"
    cpus 1
    memory "1 GB"
    input:
        tuple val(pool_alias),
              path("whitelists/?.tsv")
    output:
        tuple val(pool_alias),
              path("pool_whitelist.tsv")
    script:
    """
    cat whitelists/*.tsv > pool_whitelist.tsv
    """
}


process split_tags_by_ocm {
    // Split read tags by the OCM barcode set of the corrected barcode
    label "singlecell"
    cpus 1
    memory "4 GB"
    input:
        tuple val(meta),
              path("extract_barcodes_with_bc.tsv.zst")
        path "bc_longlist_dir"
    output:
        tuple val(meta),
              path("ob_tags/*.tsv.zst"),
              emit: tags,
              // a chunk may have no reads with a barcode from any set
              optional: true
    script:
    """
    workflow-glue split_by_ocm tags \
        bc_longlist_dir/${meta['bc_long_list']} ob_tags \
        extract_barcodes_with_bc.tsv.zst
    """
}


workflow correct_10x_barcodes {
    take: 
        extracted_barcodes
        high_qual_bc_counts
        bc_longlist_dir
    main:

        // For OCM libraries, cells are called separately for each OCM barcode
        // set. Each set is then handled as its own sample, named
        // <sample>_<set>. Barcodes are still corrected against the cells of
        // all sets in the pool so that a read cannot be assigned to the wrong
        // set by correcting against a partial whitelist.
        hq_branched = high_qual_bc_counts.branch { meta, _counts ->
            ocm: meta.multiplex == 'ocm'
            standard: true
        }
        split_counts_by_ocm(hq_branched.ocm, bc_longlist_dir)
        ocm_set_counts = split_counts_by_ocm.out.counts
            .transpose()
            .map { meta, counts ->
                def ob = counts.baseName
                [meta + [alias: "${meta.alias}_${ob}".toString(), pool_alias: meta.alias, ob: ob], counts]
            }

        generate_whitelist(hq_branched.standard.mix(ocm_set_counts))

        pool_metas = extracted_barcodes
            .map { meta, _tags -> [meta.alias, meta] }
            .unique()
        merge_ocm_whitelists(
            generate_whitelist.out.whitelist
                .filter { meta, _whitelist -> meta.pool_alias }
                .map { meta, whitelist -> [meta.pool_alias, whitelist] }
                .groupTuple(sort: { it.name }))
        pool_whitelist = generate_whitelist.out.whitelist
            .filter { meta, _whitelist -> !meta.pool_alias }
            .mix(merge_ocm_whitelists.out
                .join(pool_metas)
                .map { _alias, whitelist, meta -> [meta, whitelist] })

        // TODO: this process really has no business being here. It should be
        //       moved into main.nf as an aggregation across all the chunks
        //       in extracted_barcodes. It takes a long time per-chunk so should
        //       be left as parallel across chunks.
        assign_barcodes(
            pool_whitelist
            .cross(extracted_barcodes)
            .map {it ->
                def meta = it[0][0]
                def whitelist = it[0][1]
                def barcodes = it[1][1]
                [meta, whitelist, barcodes]})

        merge_and_publish_tsv(
            assign_barcodes.out.summary
                .concat(generate_whitelist.out.shortlist_summary)
                .groupTuple(),
            'bc_assignment_summary.tsv')

        // Split the OCM read tags so that each set is a sample
        tags_branched = assign_barcodes.out.tags.branch { meta, _tags ->
            ocm: meta.multiplex == 'ocm'
            standard: true
        }
        split_tags_by_ocm(tags_branched.ocm, bc_longlist_dir)
        ocm_set_tags = split_tags_by_ocm.out.tags
            .transpose()
            .map { meta, tags ->
                def ob = tags.name.replaceFirst(/\.tsv\.zst$/, '')
                [meta + [alias: "${meta.alias}_${ob}".toString(), pool_alias: meta.alias, ob: ob], tags]
            }

        // Combine the tag chunks to per chrom chunks and emit [meta, chr, tags]
        chr_tags = cat_tags_by_chrom(
                tags_branched.standard.mix(ocm_set_tags).groupTuple())
            .transpose()
            .map { meta, tags -> 
                def chr = tags.name.replaceFirst(/\.tsv\.zst$/, '')
                [ meta, chr, tags ]
            }

    emit:
        chr_tags = chr_tags
        white_list = generate_whitelist.out.whitelist
        hq_bc_counts = generate_whitelist.out.hq_counts.collectFile(keepHeader: true)
        // [pool alias, meta] for each sample that results from a pool. This is
        // the pool itself, or each OCM barcode set of an OCM pool.
        sample_metas = generate_whitelist.out.whitelist
            .map { meta, _whitelist -> [meta.pool_alias ?: meta.alias, meta] }
            .unique()
}
