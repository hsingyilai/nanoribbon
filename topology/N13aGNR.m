%N=13 aGNR with cell like endstate1 in folder endstate
%set parameters
t=-2.7;

%construct Hamitonian
H=zeros(26);
set1=zeros(12,2);
for i=1:12
    set1(i,:)=[2*i+1,2*i];
end
set2=zeros(12,2);
for i=1:12
    set2(i,:)=[2*i-1,2*i];
end
set2(2,:)=[3,14];
set2(7,:)=[13,24];
set2(12,:)=[25,26];
set3=[1,4;3,6;5,2;7,14;9,16;11,18;13,20;15,8;17,10;19,12;21,24;23,26;25,22];

%for parity at k=0
ka=0;
for i=1:12
    H(set1(i,1),set1(i,2))=exp(-1i*ka/2)*t;
    H(set1(i,2),set1(i,1))=conj(H(set1(i,1),set1(i,2)));
    H(set2(i,1),set2(i,2))=exp(-1i*ka/2)*t;
    H(set2(i,2),set2(i,1))=conj(H(set2(i,1),set2(i,2)));
    H(set3(i,1),set3(i,2))=exp(1i*ka)*t;
    H(set3(i,2),set3(i,1))=conj(H(set3(i,1),set3(i,2)));
end
H(set3(13,1),set3(13,2))=exp(1i*ka)*t;
H(set3(13,2),set3(13,1))=conj(H(set3(13,1),set3(13,2)));
[V0,~]=eig(H);

%for parity at k=pi/d
ka=pi/3*0.999;
for i=1:12
    H(set1(i,1),set1(i,2))=exp(-1i*ka/2)*t;
    H(set1(i,2),set1(i,1))=conj(H(set1(i,1),set1(i,2)));
    H(set2(i,1),set2(i,2))=exp(-1i*ka/2)*t;
    H(set2(i,2),set2(i,1))=conj(H(set2(i,1),set2(i,2)));
    H(set3(i,1),set3(i,2))=exp(1i*ka)*t;
    H(set3(i,2),set3(i,1))=conj(H(set3(i,1),set3(i,2)));
end
H(set3(13,1),set3(13,2))=exp(1i*ka)*t;
H(set3(13,2),set3(13,1))=conj(H(set3(13,1),set3(13,2)));
[Vpi,~]=eig(H);

%distinguish Z2
zeta=zeros(26,2);
for i=1:26
    totalV=0;
    for j=1:13
        totalV=totalV+real(V0(j,i))*real(V0(27-j,i))+imag(V0(j,i))*imag(V0(27-j,i));
    end
    if totalV>0
        zeta(i,1)=1;
    else
        zeta(i,1)=-1;
    end
    totalV=0;
    for j=1:13
        totalV=totalV+real(Vpi(j,i))*real(Vpi(27-j,i))+imag(Vpi(j,i))*imag(Vpi(27-j,i));
    end
    if totalV>0
        zeta(i,2)=1;
    else
        zeta(i,2)=-1;
    end
end

Z2=1;
for i=1:13
    for j=1:2
        Z2=Z2*zeta(i,j);
    end
end