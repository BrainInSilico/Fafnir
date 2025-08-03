import pandas as pd
from path_config import data_dir_path
import warnings
from pathlib import Path

def compute_cpm(
    raw_counts_path,
    sample_info_path,
    output_path,
    use_mapped=False,
    use_assigned=False
):
    # Charger les fichiers
    raw_counts = pd.read_csv(raw_counts_path, sep="\t", index_col=0)
    sample_info = pd.read_csv(sample_info_path, sep="\t")

    # Gérer les options conflictuelles
    if use_mapped and use_assigned:
        warnings.warn("Both 'use_mapped' and 'use_assigned' set to True. Defaulting to 'assignedPercent'.")

    # Calculer le nombre effectif de reads utilisés
    if use_assigned:
        sample_info['effective_reads'] = sample_info['totalReads'] * (sample_info['assignedPercent'] / 100)
    elif use_mapped:
        sample_info['effective_reads'] = sample_info['totalReads'] * (sample_info['mappedPercent'] / 100)
    else:
        sample_info['effective_reads'] = sample_info['totalReads']

    # Préparer la table des totaux
    sample_totals = sample_info.set_index('sampleId')['effective_reads']

    # Vérification
    if not set(raw_counts.columns).issubset(set(sample_totals.index)):
        missing = set(raw_counts.columns) - set(sample_totals.index)
        raise ValueError(f"Sample IDs missing from sample_info: {missing}")

    # Calcul du CPM
    cpm = raw_counts.copy()
    for sample in cpm.columns:
        total = sample_totals[sample]
        cpm[sample] = (raw_counts[sample] / total) * 1e6

    # Sauvegarde
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    cpm.to_csv(output_path, sep="\t")
    print(f"CPM file saved to {output_path}")

compute_cpm(
    data_dir_path / "Haemopedia-Human-RNASeq_raw.csv",
    data_dir_path / "Haemopedia-Human-RNASeq_samples.csv",
    data_dir_path / "cpm_recomputed.csv",
    use_assigned = True
)