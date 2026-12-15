%try junction in figure 3 (a) of Kuan-Sen's paper again
%parameter
V=-2.7; %nearest neighor interaction
N=3; %number of cells for both sides

%construct Hamitonian 
H=zeros(30*2*N);
set1=[1;3;6;8;11;13;15;17;20;22;24;27;29];
set2=[6,2;8,4;11,7;13,9;15,10;17,12;19,14;22,16;24,18;27,21;29,23];
set3=[3,7;5,9;6,10;8,12;11,16;13,18;15,21;17,23;19,25;20,26;22,28;24,30;27,32;29,34];
set4=[1,-4;3,-2;5,0;6,2;8,4;11,7;13,9;15,10;17,12;19,14;22,16;24,18;27,21;29,23];
set5=[1;3;7;9;11;13;15;17;19;23;25;27;29];
set6=[1;3;5;7;9;11;13;15;17;19;21;23;25;27;29];
set7=[1;3;5;7;9;13;15;17;19;21;23;25;27;29];
set8=[3;5;7;9;11;13;15;17;19;21;23;25;27;29];
set9=[1;3;5;7;9;13;15;17;19;21;23;25];

%part 1
for k=1:13
    i=set1(k);
    H(i,i+1)=V;
    H(i+1,i)=V;
end
for k=1:11
    i=set2(k,1);
    j=set2(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:14
    i=set3(k,1);
    j=set3(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
%part 2
for n=2:N-1
    for k=1:13
        i=30*(n-1)+set1(k);
        H(i,i+1)=V;
        H(i+1,i)=V;
    end
    for k=1:14
        i=30*(n-1)+set4(k,1);
        j=30*(n-1)+set4(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
    for k=1:14
        i=30*(n-1)+set3(k,1);
        j=30*(n-1)+set3(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
end
%part 3
for k=1:13
    i=30*(N-1)+set1(k);
    H(i,i+1)=V;
    H(i+1,i)=V;
end
for k=1:14
    i=30*(N-1)+set4(k,1);
    j=30*(N-1)+set4(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:14
    i=30*(N-1)+set3(k,1);
    j=30*(N-1)+set3(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
%part 4
for k=1:13
    i=30*N+set5(k);
    H(i,i+1)=V;
    H(i+1,i)=V;
end
for k=1:15
    i=30*N+set6(k);
    H(i,i-5)=V;
    H(i-5,i)=V;
end
for k=1:14
    i=30*N+set7(k);
    H(i,i+5)=V;
    H(i+5,i)=V;
end
%part 5
for n=N+2:2*N-1
    for k=1:13
        i=30*(n-1)+set5(k);
        H(i,i+1)=V;
        H(i+1,i)=V;
    end
    for k=1:14
        i=30*(n-1)+set8(k);
        H(i,i-5)=V;
        H(i-5,i)=V;
    end
    for k=1:14
        i=30*(n-1)+set7(k);
        H(i,i+5)=V;
        H(i+5,i)=V;
    end
end
%part 6
for k=1:13
    i=30*(2*N-1)+set5(k);
    H(i,i+1)=V;
    H(i+1,i)=V;
end
for k=1:14
    i=30*(2*N-1)+set8(k);
    H(i,i-5)=V;
    H(i-5,i)=V;
end
for k=1:12
    i=30*(2*N-1)+set9(k);
    H(i,i+5)=V;
    H(i+5,i)=V;
end
[eignV,D]=eig(H);

E=zeros(2*N*30,1);
for i=1:2*N*30
    E(i)=D(i,i);
end

% plot energy levels
hold on
for i=1:2*N*30
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('junction 3 (a)','FontSize',24);
ylabel('E (eV)','FontSize',22');

% plot hexagons and density of states
%type in the center of hexagons
centers=zeros(20,2);
centers(1:2,:)=[sqrt(3)*2,3;sqrt(3)*3,3];
for i=3:7
    centers(i,:)=[sqrt(3)*(i-2.5),1.5];
end
for i=8:13
    centers(i,:)=[sqrt(3)*(i-8),0];
end
for i=14:18
    centers(i,:)=[sqrt(3)*(i-13.5),-1.5];
end
centers(19:20,:)=[sqrt(3),-3;4*sqrt(3),-3];
zigzaghexagon(centers);
junction3acircles(centers,eignV(:,30*N),N)