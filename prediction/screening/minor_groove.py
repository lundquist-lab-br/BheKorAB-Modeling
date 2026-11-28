import mdtraj as md
import numpy as np
import glob
import shutil
import os
import csv

# 1. Parse metrics.csv to get confidence scores
scores_dict = {}
try:
    with open('metrics.csv', 'r') as f:
        reader = csv.reader(f)
        next(reader) # Skip the header row
        for row in reader:
            if len(row) > 9:
                score = float(row[0])  # Column 0 is confidence_score
                filepath = row[9]      # Column 9 is pdb_filepath
                filename = os.path.basename(filepath) # Strip 'predictions/result/'
                scores_dict[filename] = score
    print(f"Loaded confidence scores for {len(scores_dict)} models.")
except FileNotFoundError:
    print("Warning: metrics.csv not found. Confidence scores will be 0.0")

# 2. Load all models
pdb_files = sorted(glob.glob("*.pdb"))
traj = md.load(pdb_files)

# 3. Define the DNA minor groove selection
minor_groove_query = """
(chainid 4 or chainid 5) and (
    (resname DA A and name N3) or
    (resname DG G and name N3) or
    (resname DG G and name N2) or
    (resname DT T and name O2) or
    (resname DC C and name O2)
)
"""
minor_groove_sel = traj.topology.select(minor_groove_query)

# 4. Setup evaluation for the 4 protein chains
chain_indices = [0, 1, 2, 3]
chain_names = ['A', 'B', 'C', 'D']
target_resSeq = "67"
distance_threshold_nm = 0.55  # 5.5 Angstroms (increased for CA measurement)

chain_bound_matrix = np.zeros((traj.n_frames, 4), dtype=bool)
min_distances_matrix = np.zeros((traj.n_frames, 4)) 

for i, chain_id in enumerate(chain_indices):
    # Modified to target the CA atom for Glycine
    prot_query = f"chainid {chain_id} and resSeq {target_resSeq} and name CA"
    prot_sel = traj.topology.select(prot_query)
    
    if len(prot_sel) == 0:
        min_distances_matrix[:, i] = np.nan
        continue
        
    pairs = np.array([[p, m] for p in prot_sel for m in minor_groove_sel])
    distances = md.compute_distances(traj, pairs)
    frame_min_dists = distances.min(axis=1)
    
    min_distances_matrix[:, i] = frame_min_dists
    chain_bound_matrix[:, i] = frame_min_dists < distance_threshold_nm

total_bound_per_model = chain_bound_matrix.sum(axis=1)

# 5. Output distances AND confidence to a CSV file
csv_filename = "minor_groove_distances.csv"
with open(csv_filename, mode='w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(["Filename", "Confidence_Score", "Chain_A_CA(A)", "Chain_B_CA(A)", 
                     "Chain_C_CA(A)", "Chain_D_CA(A)", "Total_Bound_Chains"])
    
    for idx in range(traj.n_frames):
        filename = pdb_files[idx]
        conf = scores_dict.get(filename, 0.0)
        
        dists_angstroms = [
            f"{val * 10:.2f}" if not np.isnan(val) else "NaN" 
            for val in min_distances_matrix[idx]
        ]
        
        row = [filename, f"{conf:.4f}"] + dists_angstroms + [total_bound_per_model[idx]]
        writer.writerow(row)

# Print a quick distribution summary
print("\nBinding Distribution:")
for score in range(5):
    count = np.sum(total_bound_per_model == score)
    print(f"Models with {score}/4 monomers embedded: {count}")

# 6. Filter, Sort, and Copy
required_bound_chains = 4 
successful_frames = np.where(total_bound_per_model >= required_bound_chains)[0]

# Build a list of tuples containing (Confidence_Score, Filename) for the successful models
success_list = []
for idx in successful_frames:
    filename = pdb_files[idx]
    conf = scores_dict.get(filename, 0.0)
    success_list.append((conf, filename))

# Sort the list based on confidence score (descending)
success_list.sort(key=lambda x: x[0], reverse=True)

output_dir = f"minor_groove_bound_{required_bound_chains}_sorted"
os.makedirs(output_dir, exist_ok=True)

print(f"\nExtracting and sorting {len(success_list)} models...")
for rank, (conf, filename) in enumerate(success_list, start=1):
    # Create the new filename with rank prefix (e.g., 001_result_model_240.pdb)
    new_filename = f"{rank:03d}_{filename}"
    
    shutil.copy(filename, os.path.join(output_dir, new_filename))
    print(f"Rank {rank:03d} | Confidence: {conf:.4f} | Saved as: {new_filename}")
