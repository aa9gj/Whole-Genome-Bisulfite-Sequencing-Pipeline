# rename dirs and files to include run1, to differentiate from the second batch of data
# This script renames directories and the files inside them.

echo "Starting rename process..."

# Loop through each directory matching the pattern *_L00*
for orig_dir in *_L00*/; do
    
    # --- 1. Rename the Directory ---
    orig_dir_name=${orig_dir%/}
    new_dir_name=$(echo "$orig_dir_name" | sed 's/_L00/_run1_L00/')
    
    echo "Renaming Directory: '$orig_dir_name' -> '$new_dir_name'"
    mv "$orig_dir_name" "$new_dir_name"
    
    # --- 2. Rename Files Inside the New Directory ---
    for orig_file_path in "$new_dir_name"/*_L00*_R*_001.fastq.gz; do
        orig_filename=$(basename "$orig_file_path")
        new_filename=$(echo "$orig_filename" | sed 's/_L00/_run1_L00/')
        
        echo "  -> Renaming File: '$orig_filename' -> '$new_filename'"
        mv "$orig_file_path" "$new_dir_name/$new_filename"
    done
done

echo "Process complete."
