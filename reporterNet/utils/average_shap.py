import argparse
import numpy as np
import h5py
import hdf5plugin
import os

def average_shap(shap_dict_list):
    """
    Takes a list of dictionaries containing SHAP values and averages them.
    Expects dict structure: {'raw': {'seq': ...}, 'shap': {'seq': ...}, ...}
    """
    shap_keys = ['raw', 'shap', 'projected_shap']
    total_shap_list = []

    print(f"Averaging {len(shap_dict_list)} samples...")

    for k in shap_keys:
        shap_list = []
        for i in range(len(shap_dict_list)):
            shap_dict = shap_dict_list[i]
            shap = shap_dict[k]['seq']
            shap_list.append(shap)
        
        shap_stack = np.stack(shap_list)
        shap_avg = np.average(shap_stack, axis=0)
        total_shap_list.append(shap_avg)
        
    return total_shap_list # Returns [avg_raw, avg_shap, avg_projected]

def save_to_h5(output_file, avg_data):
    """
    Saves the averaged data list back to H5 format with the correct structure.
    avg_data order corresponds to ['raw', 'shap', 'projected_shap']
    """
    keys = ['raw', 'shap', 'projected_shap']
    
    print(f"Saving to {output_file}...")
    
    with h5py.File(output_file, 'w') as f:
        for i, k in enumerate(keys):
            grp = f.create_group(k)
            grp.create_dataset('seq', data=avg_data[i], compression="gzip")

def load_h5_files(filepaths):
    """
    Takes a list of file paths directly.
    """
    shap_dict_list = []
    print(f"Loading {len(filepaths)} files...")

    for path in filepaths:
        if not os.path.exists(path):
            print(f"Warning: File not found {path}, skipping.")
            continue
            
        try:
            with h5py.File(path, 'r') as f:
                d = {
                    'raw': {'seq': f['raw']['seq'][:]},
                    'shap': {'seq': f['shap']['seq'][:]},
                    'projected_shap': {'seq': f['projected_shap']['seq'][:]},
                }
                shap_dict_list.append(d)
        except Exception as e:
            print(f"Error reading {path}: {e}")

    return shap_dict_list

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument("-l", "--list", type=str, nargs='+', required=True, 
                        help="List of h5 files to average (space separated)")
    
    parser.add_argument("-o", "--output", type=str, required=True, 
                        help="Output H5 filename")
    
    args = parser.parse_args()

    shap_dicts = load_h5_files(args.list)

    if not shap_dicts:
        print("No valid data loaded. Exiting.")
        exit(1)

    averaged_data = average_shap(shap_dicts)

    save_to_h5(args.output, averaged_data)
    
    print("Done.")