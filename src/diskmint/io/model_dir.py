"""Saving a finished model: copy the run folder (``data/``) to ``output/<name>/``.

Moved verbatim from ``disk_density.py`` in v1.8 (the old names still work).
"""

import logging
import os
import shutil

logger = logging.getLogger(__name__)


def _copy_by_extension(source_dir, destination_dir, extension, verbose=False):
    """
    The copy_files_with_extension function copies files with a specified extension from a source directory to a destination directory. It takes the following arguments:
    
    Args:
        source_dir (str): The path to the source directory where the files are located.
        destination_dir (str): The path to the destination directory where the files will be copied.
        extension (str): The extension of the files to be copied (e.g., ".txt", ".jpg").
        verbose (bool, optional): If set to True, the function will print the source and destination file paths for each copied file. Default is False.
    
    Returns:
        None.
        
        It copies files from source_dir to destination_dir
        
    Note:
        The function uses `shutil` to copy the files.
    """
    # Create the destination directory if it doesn't exist
    if not os.path.exists(destination_dir):
        os.makedirs(destination_dir)

    # Iterate over all files in the source directory
    for filename in os.listdir(source_dir):
        # Check if the file ends with the specified extension
        if filename.endswith(extension):
            source_file = os.path.join(source_dir, filename)
            destination_file = os.path.join(destination_dir, filename)
            shutil.copyfile(source_file, destination_file)
            if verbose:
                logger.info(f"Copied: {source_file} -> {destination_file}")


def save_model(mint, save_dir, model_dir='.'):
    """
    The savemodel function saves a model by copying specific files with given extensions from a source directory to a destination directory.
    
    Args:
        model (object): The DiskMINT model object containing the data and parameters to be saved.
        save_dir (str): The path to the destination directory where the model files will be saved.
        model_dir (str, optional): The path to the source directory where the model files are located. Default is '.' (current directory).
    """

    if not os.path.isdir(save_dir):
        os.makedirs(save_dir)

    if mint.bool_VHSE:
        extension_list = ['.inp', '.dat', '.out', '.py', '.new']
    else:  # no .new files if not using VHSE
        extension_list = ['.inp', '.dat', '.out', '.py']

    #  for ic in range(len(filein_list)):
    #  filein_name = modeldir + filein_list[ic]
    #  os.system("cp " + filein_name + " " + savedir)

    source_dir = model_dir
    destination_dir = save_dir
    logger.info('saving the model from \n%s\nto %s' % (source_dir, destination_dir))
    # Iterate over the files and copy them to the destination directory
    for extension in extension_list:
        _copy_by_extension(source_dir, destination_dir, extension)
        #  source_file = os.path.join(source_dir, file)
        #  destination_file = os.path.join(destination_dir)
        #  if os.path.isfile(source_file):
        #  print(source_file)
        #  print(destination_file)
        #  shutil.copy2(source_file, destination_file)

    # NOTE (Developing)
    # also save the set up parameter file
    para = mint.parameters
    para.write_parameters_to_csv(para.chemical_save_name+'_parameters', directory=save_dir, extension='.csv')
    
    if mint.bool_chemistry:
        # also save the chemistry part if the chemistry is runned
         
        src = os.path.join(model_dir, 'chemistry')
        dst = os.path.join(save_dir, 'chemistry')

        # Make sure the src (model_dir/chemistry) exists
        os.makedirs(src, exist_ok=True)  # <--- This line creates it if missing

        # Make sure the parent of dst exists (i.e., save_dir)
        os.makedirs(os.path.dirname(dst), exist_ok=True)

        # Remove existing save_dir/chemistry if it exists
        if os.path.exists(dst):
            shutil.rmtree(dst)

        # Copy folder
        shutil.copytree(src, dst)

        logger.info(f"Copied {src} to {dst}")
    
    return 1
