%endstate1 with 3 atom removed
%parameter
V=-2.7; %nearest neighor interaction
N=30; %number of cells

%construct Hamiltonian
H1=zeros(26*N);
set1=[1;5;7;9;11;15;17;19;21;25];
set2=[1,4;3,6;5,28;7,14;9,16;11,18;13,20;15,34;17,36;19,38;21,24;23,26;25,48];
set3=zeros(12,1);
for i=1:12
    set3(i)=2*i+1;
end
set4=[1,2;3,-12;5,6;7,8;9,10;11,12;13,-2;15,16;17,18;19,20;21,22;25,26];
set5=[1,4;3,6;7,14;9,16;11,18;13,20;21,24;23,26];

%part 1
for k=1:10
    i=set1(k);
    H1(i,i+1)=V;
    H1(i+1,i)=V;
end
for k=1:13
    i=set2(k,1);
    j=set2(k,2);
    H1(i,j)=V;
    H1(j,i)=V;
end
for k=1:12
    i=set3(k);
    H1(i,i-1)=V;
    H1(i-1,i)=V;
end
%part 2
for n=2:N-1
    for k=1:12
        i=26*(n-1)+set4(k,1);
        j=26*(n-1)+set4(k,2);
        H1(i,j)=V;
        H1(j,i)=V;
    end
    for k=1:13
        i=26*(n-1)+set2(k,1);
        j=26*(n-1)+set2(k,2);
        H1(i,j)=V;
        H1(j,i)=V;
    end
    for k=1:12
        i=26*(n-1)+set3(k);
        H1(i,i-1)=V;
        H1(i-1,i)=V;
    end
end
%part 3
for k=1:12
    i=26*(N-1)+set4(k,1);
    j=26*(N-1)+set4(k,2);
    H1(i,j)=V;
    H1(j,i)=V;
end
for k=1:8
    i=26*(N-1)+set5(k,1);
    j=26*(N-1)+set5(k,2);
    H1(i,j)=V;
    H1(j,i)=V;
end
for k=1:12
    i=26*(N-1)+set3(k);
    H1(i,i-1)=V;
    H1(i-1,i)=V;
end
%remove the atom
H=zeros(26*N-3);
for i=1:7
    for j=1:7
        H(i,j)=H1(i,j);
    end
end
for i=8:26*N-3
    for j=1:7
        H(i,j)=H1(i+3,j);
    end
end
for i=1:7
    for j=8:26*N-3
        H(i,j)=H1(i,j+3);
    end
end
for i=8:26*N-3
    for j=8:26*N-3
        H(i,j)=H1(i+3,j+3);
    end
end
[eignV,D]=eig(H);

E=zeros(26*N-3,1);
for i=1:26*N-3
    E(i)=D(i,i);
end

%plot energy levels
hold on
for i=1:26*N-3
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('endstate11','FontSize',24);
ylabel('E (eV)','FontSize',22');

%plot DOS on hexagons
%assign center for each hexagon
figure;
centers=zeros(11*(N-1)+5,2);
centers(1,:)=[-1.5,5*sqrt(3)/2];
for i=2:5
    centers(i,:)=[0,(4-i)*sqrt(3)];
end
for i=6:10
    centers(i,:)=[1.5,(7.5-i)*sqrt(3)];
end
centers(11,:)=[3,-2*sqrt(3)];
for i=2:N-1
    centers(11*(i-1)+1:11*(i-1)+11,:)=centers(1:11,:)+[3*(i-1),0];
end
centers(11*(N-1)+1,:)=[(N-1)*3-1.5,5*sqrt(3)/2];
for i=2:4
    centers(11*(N-1)+i,:)=[(N-1)*3,(3-i)*sqrt(3)];
end
centers(11*(N-1)+5,:)=[(N-1)*3+1.5,-5*sqrt(3)/2];
centers(3,:)=[3,-2*sqrt(3)]; %hide the hexagon
centers(4,:)=[3,-2*sqrt(3)];

%assign position for each atom
r1=zeros(26*N,2);
for i=1:N
    for j=1:3
        r1(26*(i-1)+j,:)=[-2.5+rem(j,2)*0.5+3*(i-1),(7-j)*sqrt(3)/2];
    end
    for j=4:13
        r1(26*(i-1)+j,:)=[-1+rem(j,2)*0.5+3*(i-1),(10-j)*sqrt(3)/2];
    end
    for j=14:23
        r1(26*(i-1)+j,:)=[0.5+rem(j,2)*0.5+3*(i-1),(17-j)*sqrt(3)/2];
    end
    for j=24:26
        r1(26*(i-1)+j,:)=[2+rem(j,2)*0.5+3*(i-1),(20-j)*sqrt(3)/2];
    end
end
r=zeros(26*N-3,2);
for i=1:7
    r(i,:)=r1(i,:);
end
for i=8:26*N-3
    r(i,:)=r1(i+3,:);
end

A=sum(abs(eignV(:,13*N-1)).^2);
armchairhexagon(centers);
hold on
for i=1:26*N-3
    if eignV(i,13*N-1)~=0
        plot(r(i,1),r(i,2),'or','MarkerSize',abs(eignV(i,13*N-1)).^2/A*200,'MarkerFace','r'); %plot circles with total size=200
    end
end
hold off