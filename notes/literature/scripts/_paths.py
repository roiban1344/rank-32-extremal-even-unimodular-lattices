"""Locations of the code of this repository and of the unpacked database.
RANK32_CODE: the directory code/ of this repository (default: found from this file)
RANK32_DB:   the directory of the unpacked release asset database-v2.tar.gz (default: ./database-v2)"""
import os, sys
from pathlib import Path
CODE = os.environ.get('RANK32_CODE', str(Path(__file__).resolve().parents[3] / 'code'))
DB = os.environ.get('RANK32_DB', 'database-v2')
sys.path.insert(0, CODE)
