clear all;
tic

N=4;  kappa_a=1;  F1 = 0.1;J=1;k=1;
M=50;

% Define cavity field and atomic operators
a = tensor(destroy(N),identity(N));
b = tensor(identity(N),destroy(N));
 for m=1:M
     m
     U=2*m/M-1;
     xx(m)=U;
     
     for m1=1:M
           detla1=4*m1/M-2;
            
G=(F1^2 *(-2* J^2 *(k^2 - 12* detla1^2) + (k^2 +  4 *detla1^2)^2))/(24* J^4* detla1)
     xx1(m1)= detla1;
      
   
     
    
        
H =  detla1*a'*a+ detla1*b'*b+U*a'*a'*a*a+U*b'*b'*b*b ...
+J*(a'*b+b'*a)+   G*(b'*b'+b*b)+F1*(a'+a);

  LH = -i * (spre(H) - spost(H));
        
       
          
          L1=kappa_a/2*(2*spre(a)*spost(a')-spre(a'*a)-spost(a'*a));
          L2=kappa_a/2*(2*spre(b)*spost(b')-spre(b'*b)-spost(b'*b));
       
       
L = LH+L1+L2;
% Find steady state
rhoss = steady(L);
   
         
           
          gg(m,m1)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
      
     end
  end
 

for m=1:M
     detlaa=10*m/M-5;  
    xx2(m)= detlaa;
    yy(m)=  detlaa;
     yy1(m)= -detlaa;
end



 figure
mesh(xx1,xx,log(abs(gg)))

 hold on
 plot(xx2,yy,xx2,yy1)



%  figure
% mesh(xx1,xx,log(abs(nn)))

% figure
% plot(xx1,p0,xx1,(p01),xx1,(p02),xx1,(p03))
%  figure
%  plot(xx1,log(abs(bb)),xx1,log(abs(nn1)))
%  figure
%  plot(xx1,p10,xx1,nn)
%   figure
%  plot(xx1,p01,xx1,nn1)
