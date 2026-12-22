from sequencing.analysis.full_msv.full_msv import merge, \
    separate_reads_by_genotypes, split_merged_reads_as_list, \
    align_reads_to_ms_variations_as_list, merge_fmsva_parts_as_list, \
    align_reads_to_ms_variations_part_as_list
from sequencing.analysis.parallel import close_connection_and, double_map, \
    list_iterator, map_with_params


def run_parallel(executor, sample_reads, included_reads="M", mss_version=0, ref_padding=50, amp_col_size=15000):
    # TODO: set resource.getrlimit(resource.RLIMIT_CORE) to something low for all bowtie2 related jobs
    # *currently in dworker.q
    merged_reads = executor.map(merge, sample_reads, pure=False)
    yield merged_reads

    fmsvas = map_with_params(
        executor, close_connection_and(align_reads_to_ms_variations_as_list),
        merged_reads, ref_padding, mss_version, amp_col_size,
    )
    yield fmsvas
    fhers_list = double_map(executor,list_iterator(close_connection_and(separate_reads_by_genotypes)), fmsvas) #still generator?!!?!?
    #flatten the list here
    real_fhers_list = []
    for sublist in fhers_list:
        real_fhers_list += sublist
    #yield fhers_list
    yield real_fhers_list


def run_parallel_split_alignments(executor, sample_reads, included_reads="M", reads_chunk_size=10**5, mss_version=0,
                                  ref_padding=50, amp_col_size=15000):
    # TODO: set resource.getrlimit(resource.RLIMIT_CORE) to something low for all bowtie2 related jobs
    # *currently in dworker.q
    merged_reads = executor.map(close_connection_and(merge), sample_reads, pure=False)
    yield merged_reads
    fmsv_merged_reads_parts_lists = map_with_params(
        executor, close_connection_and(split_merged_reads_as_list),
        merged_reads, reads_chunk_size, included_reads,
    )
    yield fmsv_merged_reads_parts_lists
    fmsva_parts_lists = list(double_map(
        executor, close_connection_and(align_reads_to_ms_variations_part_as_list),
        fmsv_merged_reads_parts_lists, ref_padding, mss_version, amp_col_size,
    ))
    yield fmsva_parts_lists
    # A list, since generators can't be sent between workers.
    merged_fmsvas = map_with_params(
        executor, close_connection_and(merge_fmsva_parts_as_list),
        fmsva_parts_lists, reads_chunk_size, included_reads,
    )
    yield merged_fmsvas
    fhers_list = executor.map(list_iterator(close_connection_and(separate_reads_by_genotypes)), merged_fmsvas, pure=False)
    yield fhers_list
