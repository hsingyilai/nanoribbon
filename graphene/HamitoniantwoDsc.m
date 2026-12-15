function [H] = HamitoniantwoDsc(es,ep,Vss,Vppo,Vppp,Vsp,k,a)
%Construct Hamitonian for the twoDsc case
H=zeros(4,4);
H(1,1)=es+2*Vss*(cos(k(1)*a)+cos(k(2)*a));
H(1,2)=2*1i*Vsp*sin(k(1)*a);
H(1,3)=2*1i*Vsp*sin(k(2)*a);
H(2,1)=conj(H(1,2));
H(2,2)=ep+2*Vppo*cos(k(1)*a)+2*Vppp*cos(k(2)*a);
H(3,1)=conj(H(1,3));
H(3,3)=ep+2*Vppp*cos(k(1)*a)+2*Vppo*cos(k(2)*a);
H(4,4)=ep+2*Vppp*(cos(k(1)*a)+cos(k(2)*a));
end

