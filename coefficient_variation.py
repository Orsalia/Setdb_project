#!/usr/bin/env python3
"""
coefficient_variation.py - Cell-to-Cell Heterogeneity Analysis Module
Purpose: Calculate coefficient of variation in gene expression
"""

import numpy as np
import pandas as pd
from scipy import stats
import logging
from pathlib import Path
from typing import Tuple, Dict
import matplotlib.pyplot as plt
import seaborn as sns

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


class CoefficientVariationAnalyzer:
    """Analyzer for calculating coefficient of variation in gene expression."""
    
    def __init__(self, output_dir: str = "./results"):
        """
        Initialize the analyzer.
        
        Args:
            output_dir: Directory for saving results
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        logger.info(f"Initialized CV analyzer, output: {output_dir}")
    
    def calculate_cv(self, matrix: pd.DataFrame) -> pd.Series:
        """
        Calculate coefficient of variation for each gene.
        
        CV = (standard deviation / mean) * 100
        
        Args:
            matrix: Gene expression matrix (genes x cells)
            
        Returns:
            Series of CV values indexed by gene name
        """
        logger.info(f"Calculating CV for {matrix.shape[0]} genes across {matrix.shape[1]} cells")
        
        # Calculate mean and std for each gene (row)
        means = matrix.mean(axis=1)
        stds = matrix.std(axis=1)
        
        # Calculate CV, handle division by zero
        with np.errstate(divide='ignore', invalid='ignore'):
            cv = (stds / means) * 100
            cv = cv.replace([np.inf, -np.inf], np.nan)
        
        # Remove genes with zero expression
        cv = cv.dropna()
        
        logger.info(f"Calculated CV for {len(cv)} genes (mean CV: {cv.mean():.2f})")
        
        return cv
    
    def load_expression_matrix(self, file_path: str, 
                              min_expression: float = 0.1,
                              min_cells: int = 10) -> pd.DataFrame:
        """
        Load and filter expression matrix.
        
        Args:
            file_path: Path to expression matrix file
            min_expression: Minimum mean expression threshold
            min_cells: Minimum number of cells expressing gene
            
        Returns:
            Filtered expression matrix
        """
        logger.info(f"Loading expression matrix from {file_path}")
        
        # Load matrix
        matrix = pd.read_csv(file_path, sep='\t', index_col=0)
        logger.info(f"Loaded matrix: {matrix.shape[0]} genes x {matrix.shape[1]} cells")
        
        # Filter genes
        initial_genes = matrix.shape[0]
        
        # Keep genes expressed in minimum number of cells
        cells_expressing = (matrix > 0).sum(axis=1)
        matrix = matrix[cells_expressing >= min_cells]
        
        # Keep genes with minimum mean expression
        mean_expression = matrix.mean(axis=1)
        matrix = matrix[mean_expression >= min_expression]
        
        logger.info(f"Filtered: {matrix.shape[0]} genes retained "
                   f"({initial_genes - matrix.shape[0]} removed)")
        
        return matrix
    
    def compare_conditions(self, cv_wt: pd.Series, cv_ko: pd.Series,
                          output_prefix: str = "cv_comparison") -> Dict:
        """
        Compare coefficient of variation between conditions.
        
        Args:
            cv_wt: CV values for wildtype
            cv_ko: CV values for knockout
            output_prefix: Prefix for output files
            
        Returns:
            Dictionary with comparison statistics
        """
        logger.info("Comparing CV between conditions")
        
        # Get common genes
        common_genes = cv_wt.index.intersection(cv_ko.index)
        logger.info(f"Analyzing {len(common_genes)} common genes")
        
        cv_wt_common = cv_wt[common_genes]
        cv_ko_common = cv_ko[common_genes]
        
        # Statistical comparison
        statistic, p_value = stats.mannwhitneyu(
            cv_wt_common, cv_ko_common, alternative='two-sided'
        )
        
        # Effect size (rank-biserial correlation)
        n1, n2 = len(cv_wt_common), len(cv_ko_common)
        r = 1 - (2 * statistic) / (n1 * n2)
        
        # Summary statistics
        results = {
            'n_genes': len(common_genes),
            'wt_mean': cv_wt_common.mean(),
            'wt_median': cv_wt_common.median(),
            'wt_std': cv_wt_common.std(),
            'ko_mean': cv_ko_common.mean(),
            'ko_median': cv_ko_common.median(),
            'ko_std': cv_ko_common.std(),
            'mann_whitney_u': statistic,
            'p_value': p_value,
            'effect_size': r
        }
        
        logger.info(f"WT CV: {results['wt_mean']:.2f} ± {results['wt_std']:.2f}")
        logger.info(f"KO CV: {results['ko_mean']:.2f} ± {results['ko_std']:.2f}")
        logger.info(f"Mann-Whitney U: {statistic:.2f}, p-value: {p_value:.2e}")
        
        # Save results
        results_df = pd.DataFrame([results])
        results_df.to_csv(
            self.output_dir / f"{output_prefix}_statistics.tsv",
            sep='\t', index=False
        )
        
        # Create comparison dataframe
        comparison_df = pd.DataFrame({
            'gene': common_genes,
            'CV_WT': cv_wt_common.values,
            'CV_KO': cv_ko_common.values,
            'CV_difference': cv_ko_common.values - cv_wt_common.values,
            'CV_fold_change': cv_ko_common.values / cv_wt_common.values
        })
        
        comparison_df.to_csv(
            self.output_dir / f"{output_prefix}_per_gene.tsv",
            sep='\t', index=False
        )
        
        logger.info(f"Saved comparison results to {output_prefix}_*.tsv")
        
        return results
    
    def plot_cv_comparison(self, cv_wt: pd.Series, cv_ko: pd.Series,
                          output_file: str = "cv_boxplot.pdf"):
        """
        Create boxplot comparing CV distributions.
        
        Args:
            cv_wt: CV values for wildtype
            cv_ko: CV values for knockout
            output_file: Output file path
        """
        logger.info("Creating CV comparison plot")
        
        # Get common genes
        common_genes = cv_wt.index.intersection(cv_ko.index)
        
        # Prepare data for plotting
        plot_data = pd.DataFrame({
            'Lgr5Cre': cv_wt[common_genes].values,
            'Setdb1KO': cv_ko[common_genes].values
        })
        
        # Create figure
        fig, ax = plt.subplots(figsize=(6, 8))
        
        # Boxplot
        bp = ax.boxplot([plot_data['Lgr5Cre'], plot_data['Setdb1KO']],
                        labels=['Lgr5Cre', 'Setdb1KO'],
                        patch_artist=True,
                        showfliers=False)
        
        # Color boxes
        colors = ['green', 'red']
        for patch, color in zip(bp['boxes'], colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        
        ax.set_ylabel('Coefficient of Variation (%)', fontsize=12, fontweight='bold')
        ax.set_title('Lgr5-Clusters', fontsize=14, fontweight='bold')
        ax.grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        plt.savefig(self.output_dir / output_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved plot: {output_file}")
    
    def plot_cv_distribution(self, cv_wt: pd.Series, cv_ko: pd.Series,
                            output_file: str = "cv_distribution.pdf"):
        """
        Create distribution plot comparing CV.
        
        Args:
            cv_wt: CV values for wildtype
            cv_ko: CV values for knockout
            output_file: Output file path
        """
        logger.info("Creating CV distribution plot")
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        
        # Histogram
        ax1.hist(cv_wt, bins=50, alpha=0.7, color='green', label='Lgr5Cre')
        ax1.hist(cv_ko, bins=50, alpha=0.7, color='red', label='Setdb1KO')
        ax1.set_xlabel('Coefficient of Variation (%)', fontsize=11)
        ax1.set_ylabel('Frequency', fontsize=11)
        ax1.set_title('CV Distribution', fontsize=12, fontweight='bold')
        ax1.legend()
        ax1.grid(alpha=0.3)
        
        # Density plot
        cv_wt.plot(kind='density', ax=ax2, color='green', 
                   label='Lgr5Cre', linewidth=2)
        cv_ko.plot(kind='density', ax=ax2, color='red',
                   label='Setdb1KO', linewidth=2)
        ax2.set_xlabel('Coefficient of Variation (%)', fontsize=11)
        ax2.set_ylabel('Density', fontsize=11)
        ax2.set_title('CV Density', fontsize=12, fontweight='bold')
        ax2.legend()
        ax2.grid(alpha=0.3)
        
        plt.tight_layout()
        plt.savefig(self.output_dir / output_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Saved plot: {output_file}")


def main():
    """Main execution function."""
    import argparse
    
    parser = argparse.ArgumentParser(
        description='Calculate coefficient of variation in gene expression'
    )
    parser.add_argument('--wt', required=True, help='WT expression matrix file')
    parser.add_argument('--ko', required=True, help='KO expression matrix file')
    parser.add_argument('--output-dir', default='./results/cv_analysis',
                       help='Output directory')
    parser.add_argument('--min-expression', type=float, default=0.1,
                       help='Minimum mean expression threshold')
    parser.add_argument('--min-cells', type=int, default=10,
                       help='Minimum number of cells expressing gene')
    
    args = parser.parse_args()
    
    # Initialize analyzer
    analyzer = CoefficientVariationAnalyzer(output_dir=args.output_dir)
    
    # Load data
    logger.info("===== Loading Data =====")
    wt_matrix = analyzer.load_expression_matrix(
        args.wt, args.min_expression, args.min_cells
    )
    ko_matrix = analyzer.load_expression_matrix(
        args.ko, args.min_expression, args.min_cells
    )
    
    # Calculate CV
    logger.info("===== Calculating Coefficient of Variation =====")
    cv_wt = analyzer.calculate_cv(wt_matrix)
    cv_ko = analyzer.calculate_cv(ko_matrix)
    
    # Save CV values
    cv_wt.to_csv(
        Path(args.output_dir) / 'cv_wildtype.tsv',
        sep='\t', header=True
    )
    cv_ko.to_csv(
        Path(args.output_dir) / 'cv_knockout.tsv',
        sep='\t', header=True
    )
    
    # Compare conditions
    logger.info("===== Comparing Conditions =====")
    results = analyzer.compare_conditions(cv_wt, cv_ko)
    
    # Create plots
    logger.info("===== Creating Visualizations =====")
    analyzer.plot_cv_comparison(cv_wt, cv_ko)
    analyzer.plot_cv_distribution(cv_wt, cv_ko)
    
    logger.info("===== Analysis Complete =====")
    
    # Print summary
    print("\n" + "="*50)
    print("COEFFICIENT OF VARIATION ANALYSIS SUMMARY")
    print("="*50)
    print(f"Number of genes analyzed: {results['n_genes']}")
    print(f"\nWildtype (Lgr5Cre):")
    print(f"  Mean CV: {results['wt_mean']:.2f} ± {results['wt_std']:.2f}")
    print(f"  Median CV: {results['wt_median']:.2f}")
    print(f"\nKnockout (Setdb1KO):")
    print(f"  Mean CV: {results['ko_mean']:.2f} ± {results['ko_std']:.2f}")
    print(f"  Median CV: {results['ko_median']:.2f}")
    print(f"\nStatistical Test (Mann-Whitney U):")
    print(f"  U-statistic: {results['mann_whitney_u']:.2f}")
    print(f"  P-value: {results['p_value']:.2e}")
    print(f"  Effect size: {results['effect_size']:.3f}")
    print("="*50)


if __name__ == '__main__':
    main()
