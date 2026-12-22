function s2_json(path,value)
f=fopen(path,'w','n','UTF-8');assert(f>0);clean=onCleanup(@()fclose(f));            
fwrite(f,jsonencode(value,'PrettyPrint',true),'char');
end
