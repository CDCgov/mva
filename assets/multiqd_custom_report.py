#!/usr/bin/env python
'''
@name getImagesReport.py
@author: Juan C. Castro <jcb0@cdc.gov>
@version: 0.1
@update: 28-Apr-2025
@license: GNU General Public License v3.0
'''

'''1.0 Import modules, define funcions, initialize variables'''
#======================1.1 Import modules=====================#
import fitz  # PyMuPDF
import argparse
import yaml

#=====================1.3 Define functions====================#
def extract_image_from_pdf(pdf_path, output_image_path):
    # Open the PDF file
    pdf_document = fitz.open(pdf_path)

    # Loop through each page in the PDF
    for page_number in range(len(pdf_document)):
        page = pdf_document[page_number]

        # Get the images on the page
        image_list = page.get_images(full=True)

        # Check if there are images on the page
        if image_list:
            # Extract the first image
            image_index = image_list[0][0]  # Get the first image index
            base_image = pdf_document.extract_image(image_index)
            image_bytes = base_image["image"]  # Get the image bytes

            # Save the image as a JPG file
            with open(output_image_path, "wb") as image_file:
                image_file.write(image_bytes)

            print(f"Image extracted and saved to: {output_image_path}")
            break  # Exit after extracting the first image
    else:
        print("No images found in the PDF.")

    # Close the PDF document
    pdf_document.close()


def multiqc_config(config_file_path, image_path, title):
    # Load the existing configuration file
    with open(config_file_path, 'r') as config_file:
        config = yaml.safe_load(config_file) or {}

    # Preserve any existing extra figures and add the new image if needed.
    extra_figures = config.get('extra_figures')
    if extra_figures is None:
        extra_figures = []
    elif not isinstance(extra_figures, list):
        raise ValueError("The 'extra_figures' config entry must be a list.")

    # Create a new entry for the custom image
    new_image_entry = {
        'path': image_path,
        'title': title
    }

    # Append the new image entry to the extra_figures list once.
    if new_image_entry not in extra_figures:
        extra_figures.append(new_image_entry)
    config['extra_figures'] = extra_figures

    # Write the updated configuration back to the file
    with open(config_file_path, 'w') as config_file:
        yaml.dump(config, config_file, default_flow_style=False)

    print(f"Added custom image '{image_path}' with title '{title}' to the configuration.")


def parse_args():
    parser = argparse.ArgumentParser(description="parseSequenceData.py: Create a fasta file using a TSV query file.")
    group = parser.add_argument_group('Required arguments')
    group.add_argument('-p', action='store', dest='pdf_file_path',
                       required=True, help='PDF file with the images generated from IRMA.')
    group.add_argument('-c', action='store', dest='config_file_path',
                       required=True, help='Path to the .')
    group.add_argument('-o', action='store', dest='output_image_path',
                       required=True, help='Complete path for the images to be saved. This is the same directory that will be used by MultiQC.')
    return parser.parse_args()


def main():
    args = parse_args()
    title = "Read percentages"
    extract_image_from_pdf(args.pdf_file_path, args.output_image_path)
    multiqc_config(args.config_file_path, args.output_image_path, title)

if __name__ == "__main__":
    main()

#END
