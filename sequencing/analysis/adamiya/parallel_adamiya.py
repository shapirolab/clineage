from sequencing.analysis.adamiya.adamiya import merge, create_reads_index, \
    align_primers_to_reads, separate_reads_by_amplicons,\
    align_reads_to_ms_variations, separate_reads_by_genotypes
from sequencing.analysis.parallel import close_connection_and, double_map, \
    list_iterator, map_with_params


def run_parallel(executor, sample_reads, included_reads="F", mss_version=0, read_padding=5, ref_padding=50):
    # TODO: set resource.getrlimit(resource.RLIMIT_CORE) to something low for all bowtie2 related jobs
    # *currently in dworker.q
    merged_reads = executor.map(close_connection_and(merge), sample_reads, pure=False)
    reads_indices = map_with_params(
        executor, close_connection_and(create_reads_index),
        merged_reads, included_reads, read_padding,
    )
    adam_margin_assignments = executor.map(close_connection_and(align_primers_to_reads),
        reads_indices, pure=False)
    adam_amplicon_reads_lists = executor.map(
        list_iterator(close_connection_and(separate_reads_by_amplicons)),
        adam_margin_assignments, pure=False)
    yield merged_reads, reads_indices, adam_margin_assignments, adam_amplicon_reads_lists
    adam_histograms = double_map(executor, close_connection_and(align_reads_to_ms_variations),
        adam_amplicon_reads_lists, ref_padding, mss_version)
    for fs in adam_histograms:
        fs2 = executor.map(list_iterator(close_connection_and(separate_reads_by_genotypes)), fs, pure=False)
        yield fs, fs2
