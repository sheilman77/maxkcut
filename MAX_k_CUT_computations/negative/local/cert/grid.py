import sys
from unif import std
def scan(k,arr):
 for i,j in zip(arr,arr[1:]):
  x=i/1000;y=j/1000
  assert std(k,x,y),(k,x,y)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):
   scan(k,[0,350,650,840,930,970,1000])
