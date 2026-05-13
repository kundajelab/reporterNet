import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
from scipy.ndimage import gaussian_filter
from scipy.interpolate import interpn
from scipy.stats import pearsonr, spearmanr
from matplotlib import ticker
from matplotlib.colors import Normalize

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['font.size'] = 76
plt.rcParams['axes.linewidth'] = 0.5
plt.rcParams['axes.labelsize'] = 8
plt.rcParams['xtick.labelsize'] = 8
plt.rcParams['ytick.labelsize'] = 8
plt.rcParams['xtick.major.width'] = 0.5
plt.rcParams['ytick.major.width'] = 0.5
plt.rcParams['xtick.major.size'] = 2.0
plt.rcParams['ytick.major.size'] = 2.0

def density_scatter(
    x, y,
    xlabel="MPRA log2(FC)", 
    ylabel="Prediction log2(FC)",
    ax=None,
    sort=True,
    bins=1000,         
    sigma=0,           
    point_size=0.1,    
    point_alpha=1.0, 
    figsize=(1.67, 1.67), 
    equal_axis=True,
    xlim=None,
    ylim=None,
    normalization='power'
):

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]

    own_fig = ax is None
    if own_fig:
        fig, ax = plt.subplots(figsize=figsize, dpi=300)
    else:
        fig = ax.get_figure()

    # --- Density Calculation ---
    H, x_edges, y_edges = np.histogram2d(x, y, bins=bins)
    if sigma > 0:
        H = gaussian_filter(H, sigma=sigma)
    
    x_mid = 0.5 * (x_edges[1:] + x_edges[:-1])
    y_mid = 0.5 * (y_edges[1:] + y_edges[:-1])
    z = interpn((x_mid, y_mid), H, np.vstack([x, y]).T, 
                method="linear", bounds_error=False, fill_value=0)

    if z.max() - z.min() == 0:
        z_norm = np.zeros_like(z)
    else:
        z_norm = (z - z.min()) / (z.max() - z.min())

    if sort:
        idx = z_norm.argsort()
        x, y, z_norm = x[idx], y[idx], z_norm[idx]

    r, _ = pearsonr(x, y)
    rho, _ = spearmanr(x, y)

    if normalization == 'linear':
        norm = Normalize(vmin=0, vmax=1)
    elif normalization == 'power':
        norm = PowerNorm(gamma=0.5, vmin=0, vmax=1)
    else:
        raise ValueError("Invalid normalization type. Choose 'linear' or 'power'.")
    sc = ax.scatter(
        x, y, c=z_norm, norm=norm, s=point_size, 
        alpha=point_alpha, cmap='viridis', linewidths=0, rasterized=True
    )
    if xlim is not None:
        assert ylim is not None, "Both xlim and ylim must be provided together."
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        x_tick_vals = [xlim[0], xlim[1]]
        y_tick_vals = [ylim[0], ylim[1]]

        ax.set_xticks(x_tick_vals)
        ax.set_yticks(y_tick_vals)
        formatter = ticker.FormatStrFormatter('%.2f') 
        ax.xaxis.set_major_formatter(formatter)
        ax.yaxis.set_major_formatter(formatter)

    else:
        if equal_axis:
            global_min = min(x.min(), y.min())
            global_max = max(x.max(), y.max())
            margin = (global_max - global_min) * 0.05
            lims = [global_min - margin, global_max + margin]
            
            ax.set_xlim(lims)
            ax.set_ylim(lims)
            ax.set_aspect('equal', adjustable='box')
            ax.plot(lims, lims, color='gray', linestyle='--', linewidth=0.5, alpha=0.5, zorder=0)

            # -> ONLY MIN, 0, AND MAX TICKS <-
            min_tick = np.round(lims[0], 1)
            max_tick = np.round(lims[1], 1)
            
            tick_vals = [min_tick, max_tick]
            
            ax.set_xticks(tick_vals)
            ax.set_yticks(tick_vals)
            
            formatter = ticker.FormatStrFormatter('%.1f') 
            ax.xaxis.set_major_formatter(formatter)
            ax.yaxis.set_major_formatter(formatter)

    ax.set_xlabel(xlabel, labelpad=2) 
    ax.set_ylabel(ylabel, labelpad=2)
    ax.tick_params(which='major', direction='in', top=True, right=True, pad=2)

    cbar = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.03, shrink=0.6)
    cbar.ax.tick_params(labelsize=6, length=1.5, width=0.5, direction='in', pad=1)
    cbar.outline.set_linewidth(0.5)

    stats_str = f"$r$ = {r:.2f}\n$\\rho$ = {rho:.2f}"
    # stats_str = f"$n$ = {len(x):,}\n$r$ = {r:.2f}\n$\\rho$ = {rho:.2f}"
    ax.text(0.05, 0.95, stats_str, transform=ax.transAxes, 
            fontsize=8, va='top', ha='left', linespacing=0.8)

    if own_fig:
        fig.tight_layout(pad=0.2)
            
    return ax
