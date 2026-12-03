import re
import matplotlib            # Base matplotlib functionality
import seaborn as sns
import matplotlib.pyplot as plt
import os 

def create_directories(dir_path):
    """
    Create a directory if it does not already exist.

    Args:
        dir_path: str

    Returns:
        None
    """
    if not os.path.isdir(dir_path):
        os.makedirs(dir_path)
        print(f"{dir_path} Directory created successfully!")
    else:
        print(f"{dir_path} Directory already exists!")
        
def to_snake_case(name):
    # Convert to lowercase, replace spaces and parentheses with underscores, remove multiple underscores
    name = name.lower()
    name = re.sub(r"[^\w]+", "_", name)
    name = re.sub(r"_+", "_", name)
    return name.strip("_")