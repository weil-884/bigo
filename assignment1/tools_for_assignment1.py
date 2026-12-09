"""Helper functions for Assignment 1 (GEO -> sequences -> BLAST -> alignment -> clustering)."""
from tempfile import gettempdir
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

import biotite.database.entrez as entrez
import biotite.sequence as seq
import biotite.sequence.align as align
import biotite.sequence.io.fasta as fasta
from Bio.Blast import NCBIWWW, NCBIXML


def simple_diff_expression(
    expression_df: pd.DataFrame,
    group_labels: pd.Series,
    group_a: str,
    group_b: str,
    top_n: int = 20,
) -> pd.DataFrame:
    """
    Welch's t-test per gene between two sample groups.

    Parameters
    ----------
    expression_df : DataFrame
        Rows = samples, columns = genes/probes. Values must already be on a
        log2 scale (e.g. RMA-normalised microarray intensities).
    group_labels : Series
        Same index as expression_df rows, values are group identifiers.
    group_a, group_b : str
        Names of the two groups to compare (fold change is a vs b).
    top_n : int
        Number of genes with the smallest p-values to return.

    Returns
    -------
    DataFrame with columns: gene, t_stat, p_value, abs_t, log2_fc
    """
    mask_a = group_labels == group_a
    mask_b = group_labels == group_b

    results = []
    for col in expression_df.columns:
        vals_a = expression_df.loc[mask_a, col].dropna().values
        vals_b = expression_df.loc[mask_b, col].dropna().values
        if len(vals_a) < 2 or len(vals_b) < 2:
            continue

        t_stat, p_val = ttest_ind(vals_a, vals_b, equal_var=False)
        # data is already log2, so the log2 fold change is a difference of means
        log2_fc = vals_a.mean() - vals_b.mean()

        results.append({
            "gene": col,
            "t_stat": t_stat,
            "p_value": p_val,
            "abs_t": abs(t_stat),
            "log2_fc": log2_fc,
        })

    results_df = pd.DataFrame(results)
    return results_df.sort_values("p_value").head(top_n).reset_index(drop=True)


def fetch_gene_cds(
    gene_name: str,
    organism: str = "Homo sapiens",
    number: int = 5,
) -> Optional[str]:
    """
    Fetch the RefSeq mRNA sequence of a gene from NCBI Nuccore.

    Note: this is the full transcript (5' UTR + CDS + 3' UTR), not the bare CDS.
    The CDS is recovered later by translate_dna_to_protein(), which keeps the
    longest open reading frame.
    """
    query = f"{gene_name}[Gene Name] AND {organism}[Organism] AND mRNA[Filter] AND RefSeq[Filter]"
    ids = entrez.search(query, db_name="nuccore", number=number)

    if not ids:
        # fall back to non-RefSeq mRNA records
        query = f"{gene_name}[Gene Name] AND {organism}[Organism] AND mRNA[Filter]"
        ids = entrez.search(query, db_name="nuccore", number=number)

    if not ids:
        print(f"  Gene '{gene_name}' not found.")
        return None

    file_path = entrez.fetch(
        ids[0], gettempdir(), suffix="fa",
        db_name="nuccore", ret_type="fasta",
        overwrite=True,
    )
    fasta_file = fasta.FastaFile.read(file_path)
    return str(fasta.get_sequence(fasta_file))


def save_fasta(header: str, sequence_str: str, filepath: str):
    """Save a single sequence as a FASTA file."""
    fasta_file = fasta.FastaFile()
    fasta_file[header] = sequence_str
    fasta_file.write(filepath)


def translate_dna_to_protein(dna_str: str) -> str:
    """
    Translate a DNA/mRNA string and return the longest ORF as a protein string
    (without the terminal '*' stop symbol).

    Uses Biotite's translate(complete=False), which scans all start codons in the
    three forward frames, so UTRs around the CDS are ignored.
    """
    nuc_seq = seq.NucleotideSequence(dna_str)
    proteins, _ = nuc_seq.translate(complete=False)
    if not proteins:
        raise ValueError("No open reading frames found in the sequence.")
    return str(max(proteins, key=len)).rstrip("*")  # drop the stop codon symbol


def run_blastp(
    protein_seq: str,
    database: str = "nr",
    hitlist_size: int = 100,
    expect: float = 10.0,
):
    """
    Submit a BLASTp query to NCBI (remote, can take several minutes).

    Returns the parsed BLAST record (Bio.Blast.NCBIXML.read).
    """
    print(f"submitting BLASTp query ({len(protein_seq)} amino acids, hitlist_size={hitlist_size})...")
    print("this may take several minutes")
    result_handle = NCBIWWW.qblast(
        "blastp", database, protein_seq,
        hitlist_size=hitlist_size,
        expect=expect,
    )
    blast_record = NCBIXML.read(result_handle)
    result_handle.close()
    print(f"BLAST complete => {len(blast_record.alignments)} hits found")
    return blast_record


def blast_results_to_df(blast_record, top_n: int = 10) -> pd.DataFrame:
    """
    Top N BLAST hits as a DataFrame (statistics taken from each hit's best HSP).

    Columns: rank, accession, description, identity_pct, e_value, bit_score,
             align_length, query_cover_pct
    """
    rows = []
    for i, alignment in enumerate(blast_record.alignments[:top_n]):
        hsp = alignment.hsps[0]
        rows.append({
            "rank": i + 1,
            "accession": alignment.accession,
            "description": alignment.hit_def[:80],
            "identity_pct": round(hsp.identities / hsp.align_length * 100, 1),
            "e_value": hsp.expect,
            "bit_score": round(hsp.bits, 1),
            "align_length": hsp.align_length,
            "query_cover_pct": round(hsp.align_length / blast_record.query_length * 100, 1),
        })
    return pd.DataFrame(rows)


def extract_hit_sequences(blast_record, indices: List[int]) -> List[Tuple[str, str]]:
    """
    (accession, sequence) pairs for the given hit indices (0-based).

    The sequence is the aligned part of the hit from its best HSP with gaps
    removed, i.e. only the region that matched the query, not the full protein.
    """
    results = []
    for idx in indices:
        if idx >= len(blast_record.alignments):
            continue
        aln = blast_record.alignments[idx]
        results.append((aln.accession, aln.hsps[0].sbjct.replace("-", "")))
    return results


def _protein_matrix(matrix_name: str) -> align.SubstitutionMatrix:
    alphabet = seq.ProteinSequence.alphabet
    return align.SubstitutionMatrix(alphabet, alphabet, matrix_name)


def pairwise_protein_alignment(
    seq1_str: str,
    seq2_str: str,
    matrix_name: str = "BLOSUM62",
    gap_penalty: tuple = (-10, -1),
) -> Tuple:
    """
    Global (Needleman-Wunsch) alignment of two proteins with affine gap penalties.

    Returns
    -------
    (alignment, score, substitution_matrix)
    """
    matrix = _protein_matrix(matrix_name)
    alignments = align.align_optimal(
        seq.ProteinSequence(seq1_str), seq.ProteinSequence(seq2_str), matrix,
        gap_penalty=gap_penalty,
        terminal_penalty=True,
    )
    best = alignments[0]
    return best, best.score, matrix


def compute_pairwise_score_matrix(
    sequences: List[str],
    matrix_name: str = "BLOSUM62",
    gap_penalty: tuple = (-10, -1),
    verbose: bool = True,
) -> np.ndarray:
    """
    Symmetric NxN matrix of global alignment scores (diagonal = self-alignment).
    """
    n = len(sequences)
    score_matrix = np.zeros((n, n), dtype=float)
    matrix = _protein_matrix(matrix_name)
    prot_seqs = [seq.ProteinSequence(s) for s in sequences]

    def score(a, b):
        return align.align_optimal(
            a, b, matrix, gap_penalty=gap_penalty, terminal_penalty=True,
        )[0].score

    total_pairs = n * (n - 1) // 2
    done = 0
    for i in range(n):
        score_matrix[i, i] = score(prot_seqs[i], prot_seqs[i])
        for j in range(i + 1, n):
            score_matrix[i, j] = score_matrix[j, i] = score(prot_seqs[i], prot_seqs[j])
            done += 1
            if verbose and done % 500 == 0:
                print(f"computed {done}/{total_pairs} pairs")

    if verbose:
        print(f"done, {total_pairs} pairs computed")
    return score_matrix


def normalize_score_vectors(score_matrix: np.ndarray) -> np.ndarray:
    """
    Z-score each column of the score matrix (each column = scores against one
    reference protein), so every feature has mean 0 and std 1 before PCA/UMAP.
    """
    return StandardScaler().fit_transform(score_matrix)


def find_optimal_clusters(
    data_2d: np.ndarray,
    max_k: int = 10,
) -> Tuple[int, List[float]]:
    """
    Pick the KMeans k in [2, max_k] with the highest silhouette score.

    Returns
    -------
    (best_k, silhouette_scores for k = 2..max_k)
    """
    k_range = range(2, max_k + 1)
    scores = []
    for k in k_range:
        labels = KMeans(n_clusters=k, random_state=42, n_init=10).fit_predict(data_2d)
        scores.append(silhouette_score(data_2d, labels))
    return k_range[int(np.argmax(scores))], scores
