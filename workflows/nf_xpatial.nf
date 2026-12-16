#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

//
// MODULE: Loaded from modules/local/
//
include { CREATE_XENIUM_OBJ                        } from '../modules/local/create_xenium_object'
include { ADD_METADATA                             } from '../modules/local/add_metadata'
include { FILTER_XENIUM_OBJ                        } from '../modules/local/filter_xenium_object'
include { COMPILE_OBJECTS as COMPILE_FILTERED_OBJS } from '../modules/local/compile_objects'
include { ADD_TISSUE_COORDS                        } from '../modules/local/add_tissue_coords'
include { COMPILE_OBJECTS                          } from '../modules/local/compile_objects'
include { MERGE_XENIUM_OBJECTS                     } from '../modules/local/merge_xenium_objects'
include { COMPILE_IMAGES_TO_VIDEO                  } from '../modules/local/compile_images_to_video'
include { RENDER_SUMMARY_REPORT                    } from '../modules/local/render_summary_report'

//
// SUBWORKFLOW: Loaded from subworkflows/local/
//
include { MANUAL_ANNOTATIONS_QC               } from '../subworkflows/local/manual_annotations_qc/main'
include { SPATIAL_QC as SPATIAL_QC_PREFILTER  } from '../subworkflows/local/spatial_qc/main'
include { SPATIAL_QC as SPATIAL_QC_POSTFILTER } from '../subworkflows/local/spatial_qc/main'
include { NORMALIZE_DATA                      } from '../subworkflows/local/normalize_data/main'
include { MARKER_GENE_PAIRS_QC                } from '../subworkflows/local/marker_gene_pairs_qc/main'
include { GET_VARIABLE_FEATURES               } from '../subworkflows/local/get_variable_features'
include { CLUSTER_SEURAT                      } from '../subworkflows/local/cluster_seurat/main'
include { BANKSY                              } from '../subworkflows/local/banksy/main'
include { CLUSTER_BANKSY_SEURAT_WRAPPER       } from '../subworkflows/local/cluster_banksy_seurat_wrapper/main'
include { MERGE_CLUSTERED_XENIUM_OBJECTS      } from '../subworkflows/local/merge_clustered_xenium_objects/main'
include { CLUSTER_QC                          } from '../subworkflows/local/cluster_qc/main' 

//
// SUBWORKFLOW: Loaded from subworkflows/nf-core/
//

include { ARCHIVE_EXTRACT } from '../subworkflows/nf-core/archive_extract/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NF_XPATIAL {

    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:
    ch_versions = Channel.empty()

    ch_summary_report = Channel.of(file("$baseDir/assets/report_template.Rmd"))
        .map { report_template -> 
            def meta = ['id': 'summary_report']
            [meta, report_template]
        }
        .combine ( Channel.of(file("$baseDir/assets/style.css")) )

    ch_split_input = ch_samplesheet
        .branch {
            _meta, xenium_input, _in_metadata, _in_manual_annotation ->
                directory: xenium_input.isDirectory()
                rds: xenium_input.name.toLowerCase().endsWith('.rds')
                compressed: xenium_input.name.toLowerCase().endsWith('.tar.gz') || xenium_input.name.toLowerCase().endsWith('.zip') || xenium_input.name.toLowerCase().endsWith('.gz')
                unsupported: true
        }

    ARCHIVE_EXTRACT (
        ch_split_input.compressed
            .map { meta, xenium_input, _metadata, _manual_annotation ->
                [meta, xenium_input]
            }
    )

    //
    // MODULE: Read in xenium matrix and add metadata
    //
    CREATE_XENIUM_OBJ (
        ch_split_input.directory
            .map{
                meta, xenium_input, _metadata, _manual_annotation ->
                [meta, xenium_input]
            }
            .mix( ARCHIVE_EXTRACT.out.extracted )
    )

    ch_xenium_obj = CREATE_XENIUM_OBJ.out.xenium_obj
    ch_versions = ch_versions.mix(CREATE_XENIUM_OBJ.out.versions)

    ADD_METADATA (
        ch_xenium_obj
            .join ( 
                ch_samplesheet.map {
                    meta, _xenium_rds, metadata, _manual_annotation ->
                        [meta, metadata]
                } )
            .mix ( 
                ch_split_input.rds
                    .map { meta, xenium_rds, metadata, _manual_annotation ->
                        [meta, xenium_rds, metadata]
                    }
            )
    )

    //
    // SUBWORKFLOW: Add manual annotations and produce qc plots
    //
    MANUAL_ANNOTATIONS_QC (
        ch_samplesheet.map {meta, _xenium_input, _metadata, manual_annotation -> [meta, manual_annotation] },
        ADD_METADATA.out.metadata_xenium_obj,
        params.skip_man_ann_dim_plot
    )

    if (!params.skip_qc) {
        //
        // SUBWORKFLOW: Generate spatial QC plots before filtering
        //
        SPATIAL_QC_PREFILTER (
            MANUAL_ANNOTATIONS_QC.out.annotated_xenium_obj,
            params.skip_pre_cell_shape_qc,
            params.skip_pre_cell_shape_prop_plot,
            params.skip_pre_cell_segm_prop_plot,
            params.skip_pre_general_qc,
            params.skip_pre_general_dim_plot,
            params.skip_pre_general_vln_plot,
            params.skip_pre_general_scatter_plot,
            params.skip_pre_general_nfeature_plot,
            params.skip_pre_general_ncount_plot,
            params.skip_pre_cell_area_qc,
            params.skip_pre_area_histogram_plot,
            params.skip_pre_area_box_plot,
            params.skip_pre_area_overlap_histogram_plot
        )
    }

    //
    // MODULE: Filter the xenium data
    //
    ch_processed_object = MANUAL_ANNOTATIONS_QC.out.annotated_xenium_obj
    if (!params.skip_filtering) {
        FILTER_XENIUM_OBJ (
            MANUAL_ANNOTATIONS_QC.out.annotated_xenium_obj
        )

        ch_processed_object = FILTER_XENIUM_OBJ.out.filtered_xenium_obj

        ch_summary_report = ch_summary_report
            .combine (
                FILTER_XENIUM_OBJ.out.filtered_stats_csv
                    .map{ _meta, filtered_stat -> [1, filtered_stat] }
                    .groupTuple()
                    .map{ _key, filtered_file_list -> [filtered_file_list] }
            )
    } else {
        ch_summary_report = ch_summary_report.combine([])
    }

    if (!params.skip_qc && !params.skip_filtering) {
        //
        // SUBWORKFLOW: Generate spatial QC plots after filtering
        //
        SPATIAL_QC_POSTFILTER (
            ch_processed_object,
            params.skip_post_cell_shape_qc,
            params.skip_post_cell_shape_prop_plot,
            params.skip_post_cell_segm_prop_plot,
            params.skip_post_general_qc,
            params.skip_post_general_dim_plot,
            params.skip_post_general_vln_plot,
            params.skip_post_general_scatter_plot,
            params.skip_post_general_nfeature_plot,
            params.skip_post_general_ncount_plot,
            params.skip_post_cell_area_qc,
            params.skip_post_area_histogram_plot,
            params.skip_post_area_box_plot,
            params.skip_post_area_overlap_histogram_plot
        )

        ch_summary_report = ch_summary_report
            .combine ( SPATIAL_QC_POSTFILTER.out.dim_plot.map {_meta, dim_plot -> [dim_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.vln_plot.map {_meta, vln_plot -> [vln_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.feature_scatter_plot.map {_meta, feat_scatter_plot -> [feat_scatter_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.nfeature_plot.map {_meta, nfeature_plot -> [nfeature_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.ncount_plot.map {_meta, ncount_plot -> [ncount_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.cell_shape_plot.map{_meta, cell_shape_plot -> [cell_shape_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.cell_segm_plot.map {_meta, cell_segm_plot -> [cell_segm_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.area_histogram_plot.map {_meta, area_histogram_plot -> [area_histogram_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.area_box_plot.map {_meta, area_box_plot -> [area_box_plot]}.ifEmpty([]) )
            .combine ( SPATIAL_QC_POSTFILTER.out.area_overlapping_histogram_plot.map {_meta, area_histogram_plot -> [area_histogram_plot]}.ifEmpty([]) )

    }

    //
    // SUBWORKFLOW: Normalize xenium objects
    //
    NORMALIZE_DATA (
        ch_processed_object,
        params.normalization_method ? params.normalization_method.split(',').collect { it.trim() } : [],
        params.skip_qc || params.skip_norm_ncount,
        params.skip_qc || params.skip_norm_nfeature
    )

    //
    // SUBWORKFLOW: Generate qc plots for all marker gene pairings
    //
    if (!params.skip_marker_gene_qc) {
        MARKER_GENE_PAIRS_QC (
            NORMALIZE_DATA.out.normalized_objects,
            params.marker_gene_list,
            params.skip_gene_list_filtering,
            params.skip_marker_barnyard_plot
        )
        ch_versions = ch_versions.mix(MARKER_GENE_PAIRS_QC.out.versions)
    }

    //
    // MODULE: Add tissue coordiates to metadata
    //
    ADD_TISSUE_COORDS ( NORMALIZE_DATA.out.compiled_norm_objects )

    //
    // MODULE: Merge xenium objects
    //
    MERGE_XENIUM_OBJECTS ( ADD_TISSUE_COORDS.out.tissue_coords_xenium_obj )

    //
    // SUBWORKFLOW: Find Variable Features
    //
    GET_VARIABLE_FEATURES ( 
        MERGE_XENIUM_OBJECTS.out.merged_xenium_obj,
        params.skip_banksy_vf_filter
    )

    def cluster_methods = params.clustering_methods.split(',').collect { it.trim() }
    //
    // SUBWORKFLOW: Perform Seurat clustering on xenium objects
    //

    ch_cluster_params = channel.empty()
    ch_seurat_clustered_objs = channel.empty()
    if (cluster_methods.contains('Seurat')) {
        CLUSTER_SEURAT (
            GET_VARIABLE_FEATURES.out.vf_xenium_obj,
            params.dim_Seurat.split(',').collect { it as Integer },
            params.res_Seurat.split(',').collect { it as Float },
            params.skip_qc || params.skip_tsne_plot,
            params.skip_harmony
        )

        ch_cluster_params = CLUSTER_SEURAT.out.seurat_clustered_xenium_obj
            .map {meta, xenium_obj ->
                def norm_method = meta.normalization
                [norm_method, meta]
            }
            .distinct()
        
        ch_seurat_clustered_objs = CLUSTER_SEURAT.out.seurat_clustered_xenium_obj
    }

    //
    // SUBWORKFLOW: Perform BANKSY clustering on xenium objects
    //
    ch_banksy_clustered_objs = channel.empty()
    if (cluster_methods.contains('BANKSY')) {
        BANKSY (
            params.skip_banksy_vf_filter ? GET_VARIABLE_FEATURES.out.vf_xenium_obj : GET_VARIABLE_FEATURES.out.vf_subset_obj,
            params.lambda_BANKSY.split(',').collect { it as Float },
            params.k_geom_BANKSY.split(',').collect { it as Integer },
            params.nPCs_BANKSY.split(',').collect { it as Integer },
            params.res_BANKSY.split(',').collect { it as Float },
            params.use_agf_BANKSY,
            params.skip_harmony
        )

        ch_cluster_params = ch_cluster_params
            .mix (
                BANKSY.out.banksy_clustered_xenium_obj
                    .map {meta, xenium_obj ->
                        def norm_method = meta.normalization
                        [norm_method, meta]
                    }
                    .distinct()
            )
        
        ch_banksy_clustered_objs = BANKSY.out.banksy_clustered_xenium_obj
    }

    //
    // SUBWORKFLOW: Perform BANKSY clustering on xenium objects using Seurat wrapper
    //

    ch_banksy_seurat_clustered_objs = channel.empty()
    if (cluster_methods.contains('BANKSYSeurat')) {
        CLUSTER_BANKSY_SEURAT_WRAPPER (
            params.skip_banksy_vf_filter ? GET_VARIABLE_FEATURES.out.vf_xenium_obj : GET_VARIABLE_FEATURES.out.vf_subset_obj,
            params.lambda_BANKSY.split(',').collect { it as Float },
            params.k_geom_BANKSY.split(',').collect { it as Integer },
            params.nPCs_BANKSY.split(',').collect { it as Integer },
            params.res_BANKSY.split(',').collect { it as Float },
            params.use_agf_BANKSY,
            params.skip_harmony
        )

        ch_cluster_params = ch_cluster_params
            .mix (
                CLUSTER_BANKSY_SEURAT_WRAPPER.out.clustered_xenium_obj
                    .map {meta, xenium_obj ->
                        def norm_method = meta.normalization
                        [norm_method, meta]
                    }
                    .distinct()
            )
        
        ch_banksy_seurat_clustered_objs = CLUSTER_BANKSY_SEURAT_WRAPPER.out.clustered_xenium_obj
    }

    //
    // SUBWORKFLOW: Merge Seurat and BANKSY clustered xenium objects
    //
    MERGE_CLUSTERED_XENIUM_OBJECTS (
        GET_VARIABLE_FEATURES.out.vf_xenium_obj,
        ch_banksy_clustered_objs
            .mix( ch_seurat_clustered_objs )
            .mix( ch_banksy_seurat_clustered_objs)
    )

    //
    // SUBWORKFLOW: Generate clustering QC plots
    //
    if (!params.skip_qc) {
        CLUSTER_QC (
            MERGE_CLUSTERED_XENIUM_OBJECTS.out.cluster_merged_obj
                .map { meta, xenium_obj ->
                    def norm_method = meta.normalization
                    [norm_method, meta, xenium_obj]
                }
                .combine(ch_cluster_params, by:0)
                .map { norm_method, merged_meta, xenium_obj, param_meta ->
                    [ param_meta, xenium_obj]
                },
            params.marker_gene_list ?: GET_VARIABLE_FEATURES.out.gene_list,
            params.skip_qc || params.skip_cluster_umap_plot,
            params.skip_qc || params.skip_cluster_split_plot,
            params.skip_qc || params.skip_cluster_vln_plot,
            params.skip_qc || params.skip_cluster_dot_plot,
            params.skip_harmony
        )
    }

    //
    // MODULE: Compile images into video
    //
    COMPILE_IMAGES_TO_VIDEO (
        CLUSTER_QC.out.umap_plot
            .map { meta, umap_plot ->
                def new_meta = [ 
                    'id': meta.id,
                    'normalization': meta.normalization,
                    'clustering_method': meta.clustering_method,
                    'plot_type': 'umap'
                ]
                [new_meta, umap_plot]
            }
            .mix (
                CLUSTER_QC.out.split_cluster_plot
                    .map { meta, split_cluster_plot ->
                        def new_meta = [ 
                            'id': meta.id,
                            'normalization': meta.normalization,
                            'clustering_method': meta.clustering_method,
                            'plot_type': 'split_cluster'
                        ]
                        [new_meta, split_cluster_plot]
                    }
            )
            .mix (
                CLUSTER_QC.out.marker_vln_plot
                    .map { meta, marker_vln_plot ->
                        def new_meta = [ 
                            'id': meta.id,
                            'normalization': meta.normalization,
                            'clustering_method': meta.clustering_method,
                            'plot_type': 'vln_plot'
                        ]
                        [new_meta, marker_vln_plot]
                    }
            )
            .mix (
                CLUSTER_QC.out.marker_dot_plot
                    .map { meta, marker_dot_plot ->
                        def new_meta = [ 
                            'id': meta.id,
                            'normalization': meta.normalization,
                            'clustering_method': meta.clustering_method,
                            'plot_type': 'dot_plot'
                        ]
                        [new_meta, marker_dot_plot]
                    }
            )
            .groupTuple()
            .map { meta, plot_list -> [meta, plot_list.sort{it.toString()}] }
    )

    //
    // MODULE: Create the summary report for the analysis
    //
    RENDER_SUMMARY_REPORT(
        ch_summary_report
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_ULS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SLS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DLS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VLS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_UAS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SAS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DAS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'Seurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VAS')])
        )        
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_ULB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SLB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DLB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VLB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_UAB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SAB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DAB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSY' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VAB')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_ULBS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SLBS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DLBS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'log_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VLBS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'umap' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_UABS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'split_cluster' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_SABS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'dot_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_DABS')])
        )
        .combine (
            COMPILE_IMAGES_TO_VIDEO.out.image_video
                .filter { meta, video -> 
                    meta.plot_type == 'vln_plot' &&
                    meta.normalization == 'area_norm' &&
                    meta.clustering_method == 'BANKSYSeurat' 
                }
                .map {meta, video -> [video]}
                .ifEmpty([file('NO_VABS')])
        ),
        params.min_nCount,
        params.min_nFeature,
        params.dim_Seurat,
        params.res_Seurat,
        params.lambda_BANKSY,
        params.k_geom_BANKSY,
        params.nPCs_BANKSY,
        params.res_BANKSY,
    )

    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'nf_xpatial_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    emit:
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
