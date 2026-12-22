from Bio.SeqUtils import MeltingTemp


def tm_staluc(seq, dnac=50, saltc=50):
    """
    DNA/DNA melting temperature, nearest neighbour method. Same as Biopython's
    Tm_staluc, which was removed from it in version 1.78.
    """
    return MeltingTemp.Tm_NN(
        seq,
        nn_table=MeltingTemp.DNA_NN3,
        dnac1=dnac / 2.0,
        dnac2=dnac / 2.0,
        Na=saltc,
        saltcorr=5,
    )
