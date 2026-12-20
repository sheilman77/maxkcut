"""Takes a separately verified r15.csv as input."""
import os,sys
path=os.path.abspath(sys.argv[1])
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from entry import *
lo,hi,radius=entry()
assert path.endswith('.csv')
for _ in range(2):
    lo,hi,radius=advance(9,lo,hi,radius,path[:-4],'c115',46,34)
assert lo>=867 and hi<=1100
for j,goal in [(40,('v','.002169')),(30,('z','.06811')),(50,('xi','.003272'))]:
    sharpen(9,lo,hi,'c115',readprofile(9,path),j,goal)
