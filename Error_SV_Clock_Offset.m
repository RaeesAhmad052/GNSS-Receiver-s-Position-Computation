function dR_Error_SV_Clock_Offset=Error_SV_Clock_Offset(af,Ttr,Toc)
C=299792458;
Dim1=size(af);
Order_Coef=Dim1(2);
No_SV=length(Toc);
for j=1:No_SV
    dTclk_Ofset=0;
    
    T(j)=Ttr(j)-Toc(j);

    if T(j)>302400
        T(j)=T(j)-604800;
    elseif T(j)<-302400
        T(j)=T(j)+604800;
%         end
    end
    
    for i=1:Order_Coef
        dTclk_Ofset=  dTclk_Ofset  +  af(j,i) *  ( T(j)^(i-1)  );
    end
    
    dR_Error_SV_Clock_Offset(j) = dTclk_Ofset*C ;
   
end
dR_Error_SV_Clock_Offset=dR_Error_SV_Clock_Offset';