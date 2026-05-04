from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import seaborn as sns
import pandas as pd
import numpy as np

IMAGE_DIR = Path("images")
IMAGE_DIR.mkdir(exist_ok=True)

sns.set_theme(style="whitegrid", palette="muted")
PALETTE = sns.color_palette("muted")


def plot_length_distribution(df: pd.DataFrame, save: bool = True) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.histplot(df["Length (bp)"], bins=30, kde=True, ax=ax, color=PALETTE[0])
    ax.set_title("Sequence Length Distribution", fontsize=14, fontweight="bold")
    ax.set_xlabel("Length (bp)")
    ax.set_ylabel("Count")
    ax.xaxis.set_major_formatter(mtick.FuncFormatter(lambda x, _: f"{int(x):,}"))
    plt.tight_layout()
    if save:
        fig.savefig(IMAGE_DIR / "length_distribution.png", dpi=150)
    return fig


def plot_gc_distribution(df: pd.DataFrame, save: bool = True) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(10, 5))
    sns.histplot(df["GC Content (%)"], bins=30, kde=True, ax=ax, color=PALETTE[2])
    ax.axvline(df["GC Content (%)"].mean(), color="red",
               linestyle="--", linewidth=1.5,
               label=f'Mean: {df["GC Content (%)"].mean():.1f}%')
    ax.set_title("GC Content Distribution", fontsize=14, fontweight="bold")
    ax.set_xlabel("GC Content (%)")
    ax.set_ylabel("Count")
    ax.legend()
    plt.tight_layout()
    if save:
        fig.savefig(IMAGE_DIR / "gc_distribution.png", dpi=150)
    return fig


def plot_gc_vs_length(df: pd.DataFrame, save: bool = True) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(9, 6))
    scatter = ax.scatter(
        df["Length (bp)"], df["GC Content (%)"],
        c=df["GC Content (%)"], cmap="RdYlGn",
        s=80, alpha=0.8, edgecolors="white", linewidth=0.5
    )
    plt.colorbar(scatter, ax=ax, label="GC Content (%)")
    ax.set_title("GC Content vs Sequence Length", fontsize=14, fontweight="bold")
    ax.set_xlabel("Sequence Length (bp)")
    ax.set_ylabel("GC Content (%)")
    ax.xaxis.set_major_formatter(mtick.FuncFormatter(lambda x, _: f"{int(x):,}"))
    plt.tight_layout()
    if save:
        fig.savefig(IMAGE_DIR / "gc_vs_length.png", dpi=150)
    return fig


def plot_codon_usage(codon_counts: dict[str, int],
                     top_n: int = 20,
                     save: bool = True) -> plt.Figure:
    top_codons = dict(
        sorted(codon_counts.items(), key=lambda x: x[1], reverse=True)[:top_n]
    )
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.bar(top_codons.keys(), top_codons.values(), color=PALETTE[1])
    ax.set_title(f"Top {top_n} Codon Usage", fontsize=14, fontweight="bold")
    ax.set_xlabel("Codon")
    ax.set_ylabel("Count")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    if save:
        fig.savefig(IMAGE_DIR / "codon_usage.png", dpi=150)
    return fig


def plot_nucleotide_composition_summary(df: pd.DataFrame,
                                        save: bool = True) -> plt.Figure:
    means = {
        base: (df[base] / df["Length (bp)"]).mean() * 100
        for base in ["A", "T", "G", "C"]
    }
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    axes[0].bar(means.keys(), means.values(),
                color=sns.color_palette("muted", 4))
    axes[0].set_title("Mean Nucleotide Composition\n(across all transcripts)",
                      fontweight="bold")
    axes[0].set_ylabel("Mean %")
    axes[0].set_ylim(0, 35)
    for base, val in means.items():
        axes[0].text(base, val + 0.3, f"{val:.1f}%", ha="center", fontsize=10)

    sample = df.sample(min(5000, len(df)), random_state=42)
    axes[1].scatter(sample["GC Content (%)"], sample["AT Content (%)"],
                    alpha=0.3, s=8, color="steelblue")
    axes[1].set_title("GC vs AT Content\n(random sample of transcripts)",
                      fontweight="bold")
    axes[1].set_xlabel("GC Content (%)")
    axes[1].set_ylabel("AT Content (%)")

    plt.tight_layout()
    if save:
        fig.savefig(IMAGE_DIR / "nucleotide_composition_summary.png", dpi=150)
    return fig