#==================  Cq and GF Combined - Cell-2   ======================
# Cell-2: Load and prepare qPCR data for qPCR analysis
"""
Purpose:
- Load raw qPCR data from the specified file path (raw data preferred, not machine-corrected input).
- Support multiple input formats: CSV (default), RDES (.tsv), and RDML (.rdml).
- Validate the data format, headers, and data entries.
- Identify columns containing fluorescence data, excluding metadata columns.
- Set the DataFrame index to the 'Cycle' column (if present) or adjust to start at 1.
- Provide a preview of the first 5 data points with the index labeled as 'Cycle' and a summary of maximum fluorescence.
- Plot the raw fluorescence data for all specified columns to visualize the dataset.
- Add detailed debugging output to inspect the loaded data and validation results (Debug mode).

Inputs:
- file_path: String, path to the qPCR data file (from Cell-1).
- file_format: String, detected format - 'csv', 'rdes', or 'rdml' (from Cell-1).
- eval_flag: True or False, indicating Evaluation mode (from Cell-1).
- debug_flag: True or False, indicating Debug mode (from Cell-1).
- debug_display_flag: True or False, indicating Debug plot display (from Cell-1).
- output_dir: String, path to the outputs directory (from Cell-1).

Outputs:
- df: DataFrame containing the qPCR fluorescence data, with index set to cycles starting at 1.
- columns_to_fit: List of column names with fluorescence data to process in subsequent cells.
- sample_targets: Dict mapping each fluorescence column → Target name (RDML/RDES when present;
  `"unknown"` for generic CSV or missing target metadata). Does not alter the fluorescence DF shape.
- color_by_target: True when at least one sample has a named Target; False for all-unknown input (CSV),
  which keeps the original per-sample plot colors and legends.
- target_colors / target_markers: Dicts mapping each Target → plot color / marker shape.
- sample_colors / sample_plot_styles: Dicts mapping each sample → its Target's plot color / style.
  Assigned once here and reused by the multi-sample plots in Cells 3, 6, 7, 8, and 10.
- (Optional, Debug): Save the raw data plot as a PNG file.
"""

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import os
import datetime

# Verify inputs from Cell-1
try:
    file_path, file_format, debug_flag, debug_display_flag, eval_flag, output_dir
except NameError:
    raise NameError("Required variables (file_path, file_format, debug_flag, debug_display_flag, eval_flag, output_dir) not defined. Please run Cell-1 first.")

# ============ Format-specific loading functions ============

def load_csv_data(file_path):
    """Load standard CSV format (Cycle column + sample columns). Target metadata = unknown."""
    return pd.read_csv(file_path), {}

def load_rdes_data(file_path):
    """
    Load RDES (Real-time PCR Data Essential Spreadsheet) format.
    RDES has wells/samples as rows and cycles as columns.
    This function transposes to qPyCR format (cycles as rows, samples as columns).
    Returns (DataFrame, sample_targets) where sample_targets maps column → Target (or "unknown").
    """
    print("Loading RDES format...")
    rdes_df = pd.read_csv(file_path, sep='\t')
    
    # Identify metadata columns vs cycle columns
    metadata_cols = []
    cycle_cols = []
    
    for col in rdes_df.columns:
        try:
            cycle_num = int(col)
            cycle_cols.append((col, cycle_num))
        except (ValueError, TypeError):
            metadata_cols.append(col)
    
    if not cycle_cols:
        raise ValueError("No cycle columns found in RDES file. Expected numeric column headers for cycles.")
    
    # Sort cycle columns by cycle number
    cycle_cols.sort(key=lambda x: x[1])
    cycle_col_names = [c[0] for c in cycle_cols]
    cycle_numbers = [c[1] for c in cycle_cols]
    
    # Determine sample names (use Well column if Sample names are duplicated)
    if 'Sample' in rdes_df.columns:
        if rdes_df['Sample'].duplicated().any() and 'Well' in rdes_df.columns:
            sample_names = [f"{s}_{w}" for s, w in zip(rdes_df['Sample'], rdes_df['Well'])]
        else:
            sample_names = list(rdes_df['Sample'].values)
    elif 'Well' in rdes_df.columns:
        sample_names = list(rdes_df['Well'].values)
    else:
        sample_names = [f"Sample_{i}" for i in range(len(rdes_df))]
    sample_names = [str(s) for s in sample_names]

    # Carry Target column when present (does not change fluorescence DF shape)
    if 'Target' in rdes_df.columns:
        targets = [
            str(t).strip() if pd.notna(t) and str(t).strip() else 'unknown'
            for t in rdes_df['Target']
        ]
    else:
        targets = ['unknown'] * len(sample_names)
    sample_targets = dict(zip(sample_names, targets))
    
    # Extract fluorescence data and transpose (samples as rows → samples as columns)
    fluor_data = rdes_df[cycle_col_names].values.T
    
    # Create output DataFrame with cycles as rows
    output_df = pd.DataFrame(fluor_data, index=cycle_numbers, columns=sample_names)
    output_df.index.name = "Cycle"
    
    print(f"RDES import: {len(output_df)} cycles, {len(output_df.columns)} samples")
    print(f"Cycle range: {min(cycle_numbers)} to {max(cycle_numbers)}")
    n_known = sum(1 for t in sample_targets.values() if t != 'unknown')
    print(f"Targets: {n_known}/{len(sample_targets)} samples have Target metadata")
    
    # Reset index to make Cycle a column (for consistency with CSV loading)
    output_df = output_df.reset_index()
    
    return output_df, sample_targets

def load_rdml_data(file_path):
    """
    Load RDML (Real-time PCR Data Markup Language) format.
    Parses the RDML ZIP/XML structure directly to extract raw fluorescence data.
    
    Column names use the well/react ID (unique per reaction) rather than 
    sample names (which may have replicates with the same name).
    Returns (DataFrame, sample_targets) mapping each column → <tar> id (or "unknown").
    """
    print("Loading RDML format...")
    
    import zipfile
    import xml.etree.ElementTree as ET
    
    # RDML namespace
    ns = {'rdml': 'http://www.rdml.org'}
    
    wells_data = {}
    sample_targets = {}
    max_cycles = 0
    min_cycles = float('inf')
    
    try:
        with zipfile.ZipFile(file_path, 'r') as zf:
            xml_content = zf.read('rdml_data.xml')
            root = ET.fromstring(xml_content)
            
            # Find experiments
            experiments = root.findall('rdml:experiment', ns)
            if not experiments:
                raise ValueError("No experiments found in RDML file.")
            
            print(f"Found {len(experiments)} experiment(s)")
            
            for exp in experiments:
                exp_id = exp.get('id', 'unknown')
                
                # Find runs in experiment
                runs = exp.findall('rdml:run', ns)
                print(f"Found {len(runs)} run(s) in experiment '{exp_id}'")
                
                for run in runs:
                    # Find reacts (reactions/wells)
                    reacts = run.findall('rdml:react', ns)
                    print(f"Found {len(reacts)} reactions in run")
                    
                    for react in reacts:
                        react_id = react.get('id', 'unknown')
                        
                        # Find data elements (may have multiple if multiplexed)
                        datas = react.findall('rdml:data', ns)
                        
                        for data in datas:
                            # Get target reference (always retained in sample_targets)
                            tar_elem = data.find('rdml:tar', ns)
                            target = tar_elem.get('id') if tar_elem is not None else ''
                            
                            # Use react_id as column name (unique well identifier)
                            # Append target only if multiplexed (multiple targets per well)
                            if len(datas) > 1 and target:
                                well_name = f"{react_id}_{target}"
                            else:
                                well_name = str(react_id)
                            
                            # Get amplification data points
                            adps = data.findall('rdml:adp', ns)
                            
                            cycles = []
                            fluor = []
                            for adp in adps:
                                cyc_elem = adp.find('rdml:cyc', ns)
                                fluor_elem = adp.find('rdml:fluor', ns)
                                
                                if cyc_elem is not None and fluor_elem is not None:
                                    try:
                                        cyc_val = int(float(cyc_elem.text))
                                        fluor_val = float(fluor_elem.text)
                                        cycles.append(cyc_val)
                                        fluor.append(fluor_val)
                                    except (ValueError, TypeError):
                                        continue
                            
                            if cycles:
                                wells_data[well_name] = {'cycles': cycles, 'fluor': fluor}
                                sample_targets[well_name] = target if target else 'unknown'
                                max_cycles = max(max_cycles, max(cycles))
                                min_cycles = min(min_cycles, min(cycles))
        
    except zipfile.BadZipFile:
        raise ValueError("Invalid RDML file. Expected ZIP format containing rdml_data.xml")
    
    if not wells_data:
        raise ValueError("No fluorescence data found in RDML file.")
    
    # Build DataFrame - use actual cycle range from data
    all_cycles = list(range(int(min_cycles), int(max_cycles) + 1))
    output_df = pd.DataFrame(index=all_cycles)
    output_df.index.name = "Cycle"
    
    for well_name, data in wells_data.items():
        series = pd.Series(index=data['cycles'], data=data['fluor'])
        output_df[well_name] = series.reindex(all_cycles)
    
    print(f"RDML import: {len(output_df)} cycles (range {min_cycles}-{max_cycles}), {len(output_df.columns)} wells")
    print(f"Wells: {', '.join(list(output_df.columns)[:5])}{'...' if len(output_df.columns) > 5 else ''}")
    n_known = sum(1 for t in sample_targets.values() if t != 'unknown')
    print(f"Targets: {n_known}/{len(sample_targets)} wells have Target metadata")
    
    # Reset index to make Cycle a column
    output_df = output_df.reset_index()
    
    return output_df, sample_targets

# ============ Load data based on detected format ============

try:
    if file_format == 'csv':
        df, sample_targets = load_csv_data(file_path)
    elif file_format == 'rdes':
        df, sample_targets = load_rdes_data(file_path)
    elif file_format == 'rdml':
        df, sample_targets = load_rdml_data(file_path)
    else:
        print(f"Unknown format '{file_format}', attempting CSV load...")
        df, sample_targets = load_csv_data(file_path)
except FileNotFoundError:
    raise FileNotFoundError(f"Data file not found at {file_path}. Please check the file path and ensure it exists.")
except Exception as e:
    raise Exception(f"Error loading data file: {e}")

# Normalize target map keys to strings (column names may be int-like)
sample_targets = {str(k): (v if v else 'unknown') for k, v in (sample_targets or {}).items()}

# Validate the DataFrame
if df.empty:
    raise ValueError("Loaded DataFrame is empty. Please check the data file and ensure it contains data.")

# Set the index to the 'Cycle' column if present, otherwise adjust the default index
cycle_column = None
for col in df.columns:
    if col.lower() == 'cycle':
        cycle_column = col
        break

# Debug: show what columns we found
print(f"DEBUG: Columns in loaded data: {list(df.columns)[:10]}{'...' if len(df.columns) > 10 else ''}")
print(f"DEBUG: Cycle column found: {cycle_column}")

if cycle_column is not None:
    try:
        print(f"DEBUG: Cycle column values (first 5): {df[cycle_column].head().tolist()}")
        df[cycle_column] = pd.to_numeric(df[cycle_column], errors='coerce')
        if df[cycle_column].isna().any():
            raise ValueError(f"Cycle column '{cycle_column}' contains non-numeric values. Please clean the data.")
        
        # Preserve original cycle numbers from the data file
        start_cycle = int(df[cycle_column].min())
        end_cycle = int(df[cycle_column].max())
        print(f"Note: Data uses cycles {start_cycle} to {end_cycle} (preserving original cycle numbers).")
        
        df.set_index(cycle_column, inplace=True)
    except Exception as e:
        raise ValueError(f"Error setting index to Cycle column: {e}")
else:
    df.index = range(1, len(df) + 1)
    print("Warning: No 'Cycle' column found. Using default index starting at 1.")
df.index.name = "Cycle"

# Validate column headers
unnamed_columns = [col for col in df.columns if col.startswith('Unnamed:')]
if unnamed_columns:
    raise ValueError(f"Found columns without headers: {unnamed_columns}. Please provide proper column names.")

# Identify potential metadata columns
metadata_columns = ['cycle', 'index', 'time', 'well', 'sample']
potential_metadata = [col for col in df.columns if col.lower() in metadata_columns]

# Identify fluorescence data columns
columns_to_fit = []
invalid_columns = []
for col in df.columns:
    if col.lower() in metadata_columns:
        continue
    try:
        numeric_series = pd.to_numeric(df[col], errors='coerce')
        if numeric_series.isna().any():
            invalid_rows = df.index[numeric_series.isna()].tolist()
            invalid_columns.append((col, invalid_rows))
        else:
            columns_to_fit.append(col)
    except Exception as e:
        invalid_columns.append((col, f"Error: {e}"))

if invalid_columns:
    error_msg = "Found non-numeric values or errors in the following columns:\n"
    for col, details in invalid_columns:
        error_msg += f" - {col}: {details}\n"
    raise ValueError(error_msg)

if not columns_to_fit:
    raise ValueError("No valid numeric columns found for fluorescence data. Please check the data file for numeric fluorescence values.")

# Ensure every fluorescence column has a Target entry (CSV → all "unknown")
for col in columns_to_fit:
    sample_targets.setdefault(str(col), 'unknown')

# Check for missing data
if df[columns_to_fit].isna().any().any():
    raise ValueError("Data contains missing values (NaN). Please clean the dataset or replace missing values.")

# Preview: Print cycle range and first 5 rows
print(f"\n--- Data Summary ---")
print(f"Cycle range: {df.index.min()} to {df.index.max()} ({len(df)} total cycles)")
print(f"Samples: {len(columns_to_fit)}")
n_known_targets = sum(1 for col in columns_to_fit if sample_targets.get(str(col), 'unknown') != 'unknown')
print(f"Targets known: {n_known_targets}/{len(columns_to_fit)} (others = 'unknown')")
print("\nFirst 5 rows of loaded data:")
print(df[columns_to_fit].head().to_string(index=True))
print("\nMaximum Fluorescence per Sample (Across All Rows):")
print(df[columns_to_fit].max().round(2).to_string())

# ============ Target-based plot colors (shared by later cells) ============
# Plotting only; nothing here affects the analysis.

TARGET_PALETTE = (
    '#0072B2',  # Blue
    '#E69F00',  # Amber
    '#009E73',  # Green
    '#CC79A7',  # Mauve
    '#7B3FBF',  # Violet
    '#7FA31A',  # Olive green
    '#9A5B2E',  # Brown
    '#3FB6D9',  # Sky blue
)
# Each pass through the palette uses the next marker shape (and line style for Cell-10 model lines)
TARGET_MARKERS = ('o', 's', '^', 'v', 'p', 'h', '<', '>', 'P', 'X', '*')
TARGET_MODEL_LINESTYLES = ('-', '-.', '--', ':')
UNKNOWN_TARGET_COLOR = '#A6A6A6'
UNKNOWN_TARGET_ALPHA = 0.75

def _assign_target_plot_styles(columns, targets):
    """Assign one color/marker per Target in order of first appearance; unknown is gray and last."""
    sample_target = {str(c): (targets.get(str(c), 'unknown') or 'unknown') for c in columns}
    named = []
    for t in sample_target.values():
        if t != 'unknown' and t not in named:
            named.append(t)
    if not named:
        return False, {}, {}, {}, {}

    styles = {}
    for i, t in enumerate(named):
        pass_idx, color_idx = divmod(i, len(TARGET_PALETTE))
        styles[t] = {
            'target': t,
            'color': TARGET_PALETTE[color_idx],
            'marker': TARGET_MARKERS[pass_idx % len(TARGET_MARKERS)],
            'model_linestyle': TARGET_MODEL_LINESTYLES[pass_idx % len(TARGET_MODEL_LINESTYLES)],
            'unknown': False,
        }
    if 'unknown' in sample_target.values():
        styles['unknown'] = {
            'target': 'unknown',
            'color': UNKNOWN_TARGET_COLOR,
            'marker': 'o',
            'model_linestyle': '-',
            'unknown': True,
        }
    colors_by_target = {t: s['color'] for t, s in styles.items()}
    markers_by_target = {t: s['marker'] for t, s in styles.items()}
    styles_by_sample = {c: styles[t] for c, t in sample_target.items()}
    colors_by_sample = {c: s['color'] for c, s in styles_by_sample.items()}
    return True, colors_by_target, markers_by_target, colors_by_sample, styles_by_sample

color_by_target, target_colors, target_markers, sample_colors, sample_plot_styles = _assign_target_plot_styles(
    columns_to_fit, sample_targets
)

def use_target_colors(columns):
    """True when Target coloring applies to every column in this plot."""
    if not color_by_target or not columns:
        return False
    current = globals().get('sample_targets') or {}
    for c in columns:
        style = sample_plot_styles.get(str(c))
        if style is None or style['target'] != (current.get(str(c), 'unknown') or 'unknown'):
            return False
    return True

def target_curve_kwargs(column, alpha=None):
    """Color and marker for one sample's curve; unknown samples use open, fainter markers."""
    style = sample_plot_styles[str(column)]
    kwargs = {'color': style['color'], 'marker': style['marker']}
    if style['unknown']:
        kwargs.update(markerfacecolor='none', markeredgecolor=style['color'],
                      alpha=(1.0 if alpha is None else alpha) * UNKNOWN_TARGET_ALPHA)
    elif alpha is not None:
        kwargs['alpha'] = alpha
    return kwargs

def target_model_kwargs(column, alpha=0.9):
    """Style for one sample's Cell-10 model line (dash-dot on the second palette pass)."""
    style = sample_plot_styles[str(column)]
    kwargs = {'color': style['color'], 'linestyle': style['model_linestyle'], 'alpha': alpha}
    if style['unknown']:
        kwargs.update(marker=style['marker'], markerfacecolor='none', markeredgecolor=style['color'],
                      markersize=5, markevery=5, alpha=alpha * UNKNOWN_TARGET_ALPHA)
    return kwargs

def target_legend_handles(columns, model_lines=False):
    """One legend entry per Target present in this plot, with its sample count; unknown last."""
    counts = {}
    for c in columns:
        t = sample_plot_styles[str(c)]['target']
        counts[t] = counts.get(t, 0) + 1
    handles = []
    for t in target_colors:
        if t not in counts:
            continue
        sample = next(c for c in columns if sample_plot_styles[str(c)]['target'] == t)
        if model_lines:
            kwargs = target_model_kwargs(sample)
            kwargs.pop('markevery', None)
            kwargs['linewidth'] = 2
        else:
            kwargs = target_curve_kwargs(sample)
            kwargs.update(linestyle='-', markersize=6)
        handles.append(Line2D([0], [0], label=f"{t} (n={counts[t]})", **kwargs))
    return handles

def target_legend(ax, columns, shared=(), model_lines=False, **legend_kwargs):
    """Draw the Target legend followed by shared overlay/style entries."""
    handles = target_legend_handles(columns, model_lines=model_lines) + list(shared)
    legend_kwargs.setdefault('loc', 'upper left')
    legend_kwargs.setdefault('bbox_to_anchor', (1.02, 1))
    legend_kwargs.setdefault('ncol', 2 if len(handles) > 16 else 1)
    return ax.legend(handles=handles, **legend_kwargs)

# Plot the raw fluorescence data
def plot_raw_data(df, columns, debug_flag=False, debug_display_flag=False, output_dir="outputs", file_path=""):
    """
    Plot the raw fluorescence data for all specified columns.

    Args:
        df (pd.DataFrame): DataFrame with fluorescence data.
        columns (list): List of column names to plot.
        debug_flag (bool): Save debug outputs when True.
        debug_display_flag (bool): Display debug plots when True.
        output_dir (str): Directory to save plots.
        file_path (str): Original file path for naming saved plots.
    """
    if not columns:
        print("No columns to plot.")
        return

    if not debug_display_flag and not debug_flag:
        print("Debug output disabled. Skipping plot generation.")
        return

    fig_size = (12, 8) if len(columns) <= 10 else (15, 10)
    plt.figure(figsize=fig_size, constrained_layout=True)
    cycles = df.index.values  # Use the DataFrame index as cycles
    by_target = use_target_colors(columns)
    if by_target:
        for column in columns:
            plt.plot(cycles, df[column], linestyle='-', **target_curve_kwargs(column))
    else:
        colors = plt.cm.tab10(np.linspace(0, 1, len(columns)))

        for idx, column in enumerate(columns):
            plt.plot(cycles, df[column], label=column, marker='o', linestyle='-', color=colors[idx])

    plt.axhline(y=0, color='gray', linestyle='--', linewidth=0.5)
    plt.xlabel('Cycle')
    plt.ylabel('Fluorescence Value')
    plt.title('Raw Fluorescence Data: All Cycles')
    if by_target:
        target_legend(plt.gca(), columns)
    else:
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol=2 if len(columns) > 10 else 1)
    plt.grid(True)

    if debug_flag:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        input_base_name = os.path.splitext(os.path.basename(file_path))[0]  # Handle any extension
        plot_path = os.path.join(output_dir, f'raw_data_plot--{input_base_name}--{timestamp}.png')
        plt.savefig(plot_path, bbox_inches='tight')
        print(f"Saved (Debug) raw data plot to {plot_path}")

    if debug_display_flag:
        plt.show()
        print("Plot displayed successfully.")
    else:
        plt.close()

# Plot the raw data
if columns_to_fit:
    plot_raw_data(df, columns_to_fit, debug_flag, debug_display_flag, output_dir, file_path)
else:
    print("No columns to plot.")

# Outputs: df, columns_to_fit, sample_targets, color_by_target, target_colors, target_markers, sample_colors, sample_plot_styles
