%end state in figure 1 (b) of Kuan-Sen's paper
%parameter
V=-2.7; %nearest neighor interaction
N=3; %number of cells

%construct Hamitonian
H=zeros(24*N);
set1=[1,2;3,4;6,7;8,9;11,12;13,14;15,16;17,18;20,21;22,23];
set2=[5,2;8,4;11,7;13,9;15,10;17,12;19,14;20,16;22,18];
set3=[1,4;3,7;5,9;6,10;8,12;11,16;13,18;17,21;19,23;20,24;22,26];
set4=[1,21;3,24;5,26;8,28;11,31;13,33;15,34;17,36;19,38;20,40;22,42];
set5=[1,28;3,31;5,33;6,34;8,36;11,40;13,42;17,45;19,47;20,48;22,50];
set6=[1,28;3,31;5,33;6,34;8,36;11,40;13,42;17,45;19,47;20,48];

%part1
for k=1:10
    i=set1(k,1);
    j=set1(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:9
    i=set2(k,1);
    j=set2(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:11
    i=set3(k,1);
    j=set3(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
%part2
for n=2:N-1
    for k=1:10
        i=24*(n-1)+set1(k,1);
        j=24*(n-1)+set1(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
    for k=1:11
        i=24*(n-1)+set4(k,1);
        j=24*(n-2)+set4(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
    for k=1:11
        i=24*(n-1)+set5(k,1);
        j=24*(n-2)+set5(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
end
%part3
for k=1:10
    i=24*(N-1)+set1(k,1);
    j=24*(N-1)+set1(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:11
    i=24*(N-1)+set4(k,1);
    j=24*(N-2)+set4(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:10
    i=24*(N-1)+set6(k,1);
    j=24*(N-2)+set6(k,2);
    H(i,j)=V;
    H(j,i)=V;
end

[eignV,D]=eig(H);

E=zeros(24*N,1);
for i=1:24*N
   E(i)=D(i,i);
end

%plot energy levels
hold on
for i=1:24*N
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('figure 1 (b)','FontSize',24);
ylabel('E (eV)','FontSize',22');
box on

% plot hexagons and density of states
% centers=[0,0;sqrt(3),0;2*sqrt(3),0;sqrt(3)/2,1.5;1.5*sqrt(3),1.5;2.5*sqrt(3),1.5;sqrt(3),3;1.5*sqrt(3),-1.5];
% zigzaghexagon(centers);
% figure1bcircles(centers,eignV(:,N*12+1));