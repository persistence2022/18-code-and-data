function [x,w]=ext_quadrature(n,kind)
assert(n>=2 && n==round(n));
switch kind
 case 'equal'
  x=linspace(-1,1,n)';w=ones(n,1)/n;
 case 'trapezoid'
  x=linspace(-1,1,n)';w=ones(n,1)/(n-1);w([1 end])=w([1 end])/2;
 case 'gauss'
  k=(1:n-1)';b=k./sqrt(4*k.^2-1);[V,D]=eig(diag(b,1)+diag(b,-1));[x,order]=sort(diag(D));w=V(1,order)'.^2;
 otherwise,error('ext:quadrature','Unknown quadrature');
end
assert(all(w>0) && abs(sum(w)-1)<1e-12);
end
