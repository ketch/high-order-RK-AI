from sympy import Matrix, factorial
bad=[]
for a in range(0,4):
  for b in range(0,8):
    for h in range(1,9):
      M=Matrix(h,h,lambda i,j: factorial(a+i+j)/factorial(a+b+i+j+1))
      if M.det()==0: bad.append((a,b,h))
print("singular cases:",bad)
