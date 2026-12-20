function h=future_hash(path)
f=fopen(path,'rb');assert(f>=0);c=onCleanup(@()fclose(f));b=fread(f,Inf,'*uint8');
m=java.security.MessageDigest.getInstance('SHA-256');m.update(b);x=typecast(m.digest(),'uint8');h=lower(reshape(dec2hex(x,2)',1,[]));
end
