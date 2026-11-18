#!/usr/bin/env python3

#TODO
#Usage - Run this in the directory where the samplesheet is found, and a folder is located with the fastqs sorted by "Project/Sample_ID/Sample_Name*R{1,2}*.fastq.gz"
#Usage - activate an environment or have installed pandas
#Usage - python samplesheet-processing-iseq.py --samplesheet_name SampleSheet.csv --organism SARS-CoV-2
# --samplesheet_name is the file name of the sample sheet.
# --organism is a directly used name of the virus or organism.

from sys import argv
import yaml
from os.path import realpath, basename, dirname, getmtime, exists
from os import mkdir, stat
from glob import glob
import pandas as pd
import datetime
import argparse
from argparse import RawTextHelpFormatter

def illumina_samplesheet_parser(filename):
    import csv

    # Define the path to your file
    #filename = 'experiment_data.txt'

    # Initialize variables to store different parts of the file
    header_info = {}
    data = []

    # Read the file
    with open(filename, 'r') as file:
        # Iterate over each line in the file
        for line in file:
            # Strip whitespace from ends and split by comma
            parts = line.strip().split(',')

            # Process header lines until we reach '[Data]' indicating start of data section
            if not line.startswith('[Data]'):
                if len(parts) == 2:  # Header lines with key-value pairs
                    key, value = parts
                    header_info[key] = value.strip()
                continue

            # Once '[Data]' is found, break out of loop to start processing data section next
            break

        # Create a CSV reader to process the remaining lines as CSV formatted data
        reader = csv.DictReader(file)

        # Iterate over each row in the CSV and add it to our data list as a dictionary
        for row in reader:
            data.append(row)

    # Now you have header_info as a dictionary and data as a list of dictionaries.
    #print("Header Information:")
    #for key, value in header_info.items():
    #    print(f"{key}: {value}")

    #print("\nData Records:")
    #for record in data:
    #    print(record)
    return header_info,data

def clean_illumina_data(data_list,team):
    data_df = pd.DataFrame(data_list)

    #Prepare the sampleIDs for Splitting
    if (team == 'MIST'):
        data_df["cleanedName"] = data_df['Sample_ID'].str.replace(r'Extraction_Control', 'ExtractionControl', regex=True)
        sample_id_splits = data_df['cleanedName'].str.split('_', n=3, expand=True)
    elif (team == 'GSL'):
        #TODO This must be updated to better account for off target groups generating wild control names
        # Apply replacements only on rows where Sample_ID contains '_Hela_'
        mask = data_df['Sample_ID'].str.contains('_Hela_')
        data_df.loc[mask, "cleanedName"] = data_df.loc[mask, 'Sample_ID'].str.replace(r'_Hela_', '_control_Hela_', regex=True)

        # Apply replacements only on rows where Sample_ID contains '_Water1_'
        mask = data_df['Sample_ID'].str.contains('_Water1_')
        data_df.loc[mask, "cleanedName"] = data_df.loc[mask, 'Sample_ID'].str.replace(r'_Water1_', '_control_Water1_', regex=True)

        # Apply replacements only on rows where Sample_ID contains '_HECHEC_'
        mask = data_df['Sample_ID'].str.contains('_HECHEC_')
        data_df.loc[mask, "cleanedName"] = data_df.loc[mask, 'Sample_ID'].str.replace(r'_HECHEC_', '_control_HECHEC_', regex=True)

        # Apply replacements only on rows where Sample_ID contains '_Positive26_'
        mask = data_df['Sample_ID'].str.contains('_Positive26_')
        data_df.loc[mask, "cleanedName"] = data_df.loc[mask, 'Sample_ID'].str.replace(r'_Positive26_', '_control_Positive26_', regex=True)

        # Apply replacements only on rows where Sample_ID contains '_Positive29_'
        mask = data_df['Sample_ID'].str.contains('_Positive29_')
        data_df.loc[mask, "cleanedName"] = data_df.loc[mask, 'Sample_ID'].str.replace(r'_Positive29_', '_control_Positive29_', regex=True)
        sample_id_splits = data_df['cleanedName'].str.split('_', n=3, expand=True)

    print(data_df['cleanedName'])
    # Assign new column names based on the expected format "Part1_Part2_Part3_Part4"
    if(sample_id_splits.shape[1] == 4):
        data_df['clarityid'] = sample_id_splits[0]
        data_df['csid'] = sample_id_splits[1]
        data_df['cuid'] = sample_id_splits[2]
        data_df['artifactid'] = sample_id_splits[3]
    elif(sample_id_splits.shape[1] == 3):
        data_df['clarityid'] = "notapplicable"
        data_df['csid'] = sample_id_splits[0]
        data_df['cuid'] = sample_id_splits[1]
        data_df['artifactid'] = sample_id_splits[2]
    else:
        print("number of splits did not match correctly")

    #No real well information
    #well_location_splits = data_df['Sample_Well'].str.split(':', n=1, expand=True)
    # Assign new column names based on the expected format "Part1_Part2_Part3_Part4"
    #data_df['sample_well_row'] = well_location_splits[0]
    #data_df['sample_well_col'] = well_location_splits[1]
    data_df['sample_well_row'] = "norowinfo"
    data_df['sample_well_col'] = "nowellinfo"
    return data_df

def expand_description_cols(description_info):
    #To have more columns available from the description, they need to be added to the description
    #column on the SampleSheet.csv file. This means that Clarity needs to have, or they are built after the fact
    list_of_dicts = []
    for index, row in description_info.iterrows():
        # Initialize an empty dictionary for this row
        row_dict = {}
        for item in row:
            if pd.notnull(item):  # Check if the item is not NaN or None
                key, value = item.split(':')  # Split the string into key and value
                row_dict[key.strip()] = value.strip()  # Strip whitespace and add to dict
        list_of_dicts.append(row_dict)

    # Now we can create a new DataFrame from our list of dictionaries
    description_dataframe = pd.DataFrame(list_of_dicts)
    return description_dataframe

#keep
def main():
    parser = argparse.ArgumentParser(formatter_class=RawTextHelpFormatter,
        description="SARSCOV2 file processing command line script.")
    parser.add_argument("--samplesheet_name",
        default="",
        required=False,
        help="Please provide the location of your samplesheet")
    parser.add_argument("--input_location",
        default=".",
        required=False,
        help="Please provide the input location")
    parser.add_argument("--output_location",
        default="use input location",
        required=False,
        help="Please provide the output location")
    parser.add_argument("--organism",
        default="",
        required=False,
        help="Please provide the organism of all samples run, this is not dynamic")
    parser.add_argument("--team",
        default="MIST",
        required=False,
        help="Please provide the group that made the controls. This will impact some control names")
    args = parser.parse_args()

    #Machine and Runid Data pulled from the path information where this code is run! Might need to fix this
    # Split the input location by '/'
    split_location = args.input_location.strip("/").split("/")

    # Extract the runid and machine
    runid = split_location[-1]
    print(runid)

    machine = split_location[-2]
    print(machine)


    input_location = args.input_location
    print(args.output_location == "use input location")
    if (args.output_location == "use input location"):
        output_location = input_location

    else:
        output_location = args.output_location


    header_info = {}
    data = {}
    #Get the data pulled from the file
    header_info,data = illumina_samplesheet_parser(args.samplesheet_name)


    #Process the header data and return as a dataframe
    header_df = pd.DataFrame([header_info])
    #print(header_df)
    csv_filename = f"{output_location}header_info.csv"
    print(csv_filename)
    # Save DataFrame to CSV file
    header_df.to_csv(csv_filename, index=False)

    #Process the sample data and return it
    data_df = clean_illumina_data(data,args.team)

    # Split the Description column into separate columns
    #description_cols = data_df['Description'].str.split(';', expand=True)
    #description_df = expand_description_cols(description_cols)

    #Stringify the join pieces
    #description_df['artifactid'] = description_df['Artifactid'].map(str)
    #data_df['artifactid'] = data_df['artifactid'].map(str)

    #Merge the sample data df and the description column df
    df_final = data_df
    #.merge(description_df, on = "artifactid", how = "left")
    df_final['read1'] = ""
    df_final['read2'] = ""
    for index, row in df_final.iterrows():
        # Initialize an empty dictionary for this row
        project = row['Sample_Project']
        sample_id = row['Sample_ID']
        sample_name = row['Sample_Name']
        # Build file path dynamically using project and clarity_id
        file_path  = input_location + '/' + project + '/' + sample_name + '*_R1*.fastq.gz'
        file_path2 = input_location + '/' + project + '/' + sample_name + '*_R2*.fastq.gz'
        print(file_path)
        print(file_path2)
        print(glob(file_path))
        matches = glob(file_path)
        matches2 = glob(file_path2)
        print(matches)
        print(matches2)
        if len(matches) > 0 and len(matches2) > 0:
            # Get realpath of first match
            real_path = realpath(matches[0])
            real_path2 = realpath(matches2[0])
        else:
            real_path = ""
            real_path2 = ""
        print(real_path)
        print(real_path2)
        if exists(real_path) and exists(real_path2):
            # Update 'read1' column with real_path value
            df_final.at[index, 'read1'] = real_path
            df_final.at[index, 'read2'] = real_path2
        else:
            print(f"Realpath files do not exist for index {index}")


    df_final["machine"] = machine
    df_final["runid"] = runid
    #STATICS - For now, but update to dynamics once available
    df_final["organism"] = args.organism
    df_final["lane"] = "1"
    #df_final["project"] = df_final, 'sample_plate', 'i7_index_id', 'sample_name', 'sample_id', 'sample_project', 'sample_well', 'library', 'i5_index_id'
    #Missing values from iSeq sample sheet 'Sample_Plate', 'Project', 'Library', 'Sample_Well'
    df_final['Sample_Plate'] = "ADDPLATENAME"
    df_final['Project'] = df_final["Sample_Project"]
    df_final['Library'] = "cdc-rsv-8-v1"
    df_final['Sample_Well'] = "noneprovidedonsheet"

    print(df_final)

    df_final['sample'] = df_final['csid'] + '_' + df_final['cuid'] + '_' + df_final['artifactid']
    df_final['fastq_1'] = df_final['read1']
    df_final['fastq_2'] = df_final['read2']



    #Select the final columns you would like - note these have capitals but will not later on hadoop
    # Group rows by organism and library
    grouped_ss = df_final.groupby(['organism'])

    # Iterate over each group
    for (organism), group_df in grouped_ss:
        # Select desired columns
        group_df = group_df.dropna(subset=['fastq_1'])
        nf_samplesheet = group_df[['organism','machine','runid','clarityid','csid','cuid','lane','Sample_ID','Sample_Name','Sample_Plate','Sample_Well','sample_well_row','sample_well_col','Sample_Project','index','I7_Index_ID','index2','I5_Index_ID','Library','artifactid','Project','sample','fastq_1','fastq_2']]

        # Generate file name
        csv_filename = output_location + '/' + group_df['runid'][0] + '_samplesheet_metadata_' + organism + '_nf.csv'
        print(csv_filename)
        # Save DataFrame to CSV file
        nf_samplesheet.to_csv(csv_filename, index=False, header=False)

    # Group rows by organism and library
    grouped = df_final.groupby(['organism', 'Library'])

    # Iterate over each group
    for (organism, library), group_df in grouped:
        # Select desired columns
        group_df = group_df.dropna(subset=['fastq_1'])
        nf_samplesheet = group_df[['sample', 'fastq_1', 'fastq_2']]

        # Generate file name
        current_date = datetime.datetime.now().strftime("%y%m%d")
        csv_filename = f"{output_location}/{current_date}_{organism}_{library}.csv"
        print(csv_filename)
        # Save DataFrame to CSV file
        nf_samplesheet.to_csv(csv_filename, index=False)
        #

#keep
if __name__ == "__main__":
    main()
