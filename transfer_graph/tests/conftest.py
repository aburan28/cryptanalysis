import os
import sys

# Make the package importable without installation, and ensure a seadata dir
# is discoverable if present (the session wrapper also checks known locations).
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
