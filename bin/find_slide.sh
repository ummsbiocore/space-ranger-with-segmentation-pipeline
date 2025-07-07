#!/bin/bash

validate_args() {
    if [ $# -ne 3 ]; then
        echo "Usage: $0 <directory> <metadata_tsv> <sample_id>"
        exit 1
    fi

    if [ ! -d "$1" ]; then
        echo "Directory not found: $1"
        exit 1
    fi

    if [ ! -f "$2" ]; then
        echo "Metadata TSV file not found: $2"
        exit 1
    fi
}

get_slide_from_metadata() {
    local metadata_file="$1"
    local sample_id="$2"
    
    # Get the header line to find Slide column index
    local header=$(head -n 1 "$metadata_file")
    local slide_col=$(echo "$header" | tr '\t' '\n' | grep -n "^Slide$" | cut -d: -f1)
    
    if [ -z "$slide_col" ]; then
        echo "Error: Could not find 'Slide' column in metadata file"
        exit 1
    fi
    
    # Find the row for sample_id and extract Slide column
    local slide_name=$(awk -v sid="$sample_id" -v col="$slide_col" '
        $1 == sid {print $col}
    ' FS='\t' "$metadata_file")
    
    if [ -z "$slide_name" ]; then
        echo "Error: Sample ID '$sample_id' not found in metadata file"
        exit 1
    fi
    
    echo "$slide_name"
}

find_slide() {
    local directory="$1"
    local slide_name="$2"
    
    local result=$(find "$directory" -type f -name "${slide_name}" | head -n 1)
    
    if [ -n "$result" ]; then
        echo "$result"
        return 0
    else
        echo "Error: Could not find file matching slide name: ${slide_name}"
        return 1
    fi
}

main() {
    validate_args "$@"
    local slide_name=$(get_slide_from_metadata "$2" "$3")
    find_slide "$1" "$slide_name"
}

main "$@"
