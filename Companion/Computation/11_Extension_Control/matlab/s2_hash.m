function h=s2_hash(value,isFile)
if nargin<2,isFile=false;end
if isFile
 f=fopen(value,'rb');assert(f>0);v=fread(f,inf,'*uint8');fclose(f);
else,v=unicode2native(value,'UTF-8');end
md=java.security.MessageDigest.getInstance('SHA-256');md.update(v);b=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(b,2)',1,[]));
end
