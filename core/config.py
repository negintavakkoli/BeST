import os
import sys

# Define where BeESSS lives relative to this package
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BEESSS_PATH = os.path.abspath(os.path.join(BASE_DIR, '..', 'BeESSS'))

def setup_paths():
    if BEESSS_PATH not in sys.path:
        sys.path.append(BEESSS_PATH)
    # Also add the interface directory
    interface_dir = os.path.join(BEESSS_PATH, 'interface')
    if interface_dir not in sys.path:
        sys.path.append(interface_dir)