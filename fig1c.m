clear all;
tic

N=4;  kappa_a=1;  F1 = 0.1;
M=300;

% Define cavity field and atomic operators
a = tensor(destroy(N),identity(N));
b = tensor(identity(N),destroy(N));
 for m=1:M
     m
     G=0.06*m/M-0.03;
     xx(m)=G;
     
     for m1=1:M
           detla1=10*m1/M-5;
             J=detla1; 
         U = (kappa_a^4 + 12* kappa_a^2 *detla1^2 - 32* detla1^4)/(48* detla1^3);
     xx1(m1)= detla1;
      
   
     
    
        
H =  detla1*a'*a+ detla1*b'*b+U*a'*a'*a*a+U*b'*b'*b*b ...
+J*(a'*b+b'*a)+   G*(b'*b'+b*b)+F1*(a'+a);

  LH = -i * (spre(H) - spost(H));
        
       
          
          L1=kappa_a/2*(2*spre(a)*spost(a')-spre(a'*a)-spost(a'*a));
          L2=kappa_a/2*(2*spre(b)*spost(b')-spre(b'*b)-spost(b'*b));
       
       
L = LH+L1+L2;
% Find steady state
rhoss = steady(L);
   
%            if  abs(detla1)<=0.46;
%            gg(m,m1)=2;
%            end
%            if abs(detla1)>0.46;
%                 gg(m,m1)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
%            end
           
          gg(m,m1)=trace((a'*a'*a*a)*rhoss)/(trace(a'*a*rhoss))^2;
           
     end
  end
 
% g(m)=expect(a'*a'*a*a,rhoss);
%  e(m)=expect(a'*a+b'*b,rhoss);
for m=1:M
     detlaa=10*m/M-5;  
    xx2(m)= detlaa;
    yy(m)= (F1^2* (kappa_a^4 + 6* kappa_a^2 *detlaa^2 + 40* detlaa^4))/(24* detlaa^5);
end



 figure
mesh(xx1,xx,log(abs(gg)))

hold on
plot(xx2,yy)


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
