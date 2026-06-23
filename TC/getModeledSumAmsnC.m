function [sumAmsn,sumC]=getModeledSumAmsnC(Av, Gv, Cv, mnv)

sumAmsn=zeros(1,length(Av));
sumC=sumAmsn;

m=mnv(1);
n=mnv(2);
    
    A=Av;
    G=Gv;
    C=Cv;
    
    %compute eroded volume
    sumAmsn=nansum(A(:).^m.*G(:).^n);%channel
    sumC=nansum(C(:));%hillslope
    
    
%     Echv(i)=A.cellsize.^2/basin_a(i) * nansum(A.Z(:).^m.*G.Z(:).^n);
%     Ehsv(i)=A.cellsize.^2/basin_a(i) * nansum(C(:));


