"""Optional stronger bound using j819.csv and j819.gain."""
from entry import *
import os,sys
root=Path(sys.argv[1]).absolute()
os.chdir(Path(__file__).absolute().parent)
lo,hi,radius=entry(root)
assert lo>=813 and hi<=1129
_,pf,gains=read(root,'g80')
for j,goal in [(36,('v','.004973')),(36,('z','.07969')),(42,('xi','.006425'))]:
    sharpen(8,lo,hi,'c108',pf,j,goal,gains)
lo,hi,radius=advance(root,lo,hi,R('.0456'),'j819','c108',41,24)
assert lo>=819 and hi<=1129
_,pf,gains=read(root,'j819')
sharpen(8,lo,hi,'c108',pf,42,('sum','.0098'),gains)
lo,hi,radius=advance(root,lo,hi,R('.0392'),'j819','c108',41,24)
assert lo>=821 and hi<=1129
for j,goal in [(42,('v','.004508')),(42,('xi','.005923'))]:
    sharpen(8,lo,hi,'c108',pf,j,goal,gains)
