%plot the eignstates at symmetric points for endstate1 cell for k=pi/d
%parameters
t=-2.7;

%set up Hamiltonian
H=zeros(26);
set1=[1,4;3,6;5,2;7,14;9,16;11,18;13,20;15,8;17,10;19,12;21,24;23,26;25,22];
set2=[3,2;5,4;7,6;9,8;11,10;13,12;15,14;17,16;19,18;21,20;23,22;25,24];
set3=[1,2;3,14;5,6;7,8;9,10;11,12;13,24;15,16;17,18;19,20;21,22;25,26];

for k=1:13
    i=set1(k,1);
    j=set1(k,2);
    H(i,j)=t*exp(1i*pi*0.99/3);
    H(j,i)=conj(H(i,j));
end
for k=1:12
    i=set2(k,1);
    j=set2(k,2);
    H(i,j)=t*exp(-1i*pi*0.99/6);
    H(j,i)=conj(H(i,j));
end
for k=1:12
    i=set3(k,1);
    j=set3(k,2);
    H(i,j)=t*exp(-1i*pi*0.99/6);
    H(j,i)=conj(H(i,j));
end

[V0,D0]=eig(H);

%plot atoms
centers=[-1.5,5*sqrt(3)/2;0,sqrt(3);0,0;0,-sqrt(3);1.5,-5*sqrt(3)/2];
figure('Position',[1500,500,300,400]);
armchairhexagon(centers);

hold on
plot([-1,-0.5],[4*sqrt(3)/2,3*sqrt(3)/2],'-k','LineWidth',2.5);
plot([1,0.5],[-4*sqrt(3)/2,-3*sqrt(3)/2],'-k','LineWidth',2.5);

plot([-3,-2.5],[5*sqrt(3)/2,5*sqrt(3)/2],':k','LineWidth',2.5);
plot([-2.25,-2],[3.5*sqrt(3)/2,4*sqrt(3)/2],':k','LineWidth',2.5);

plot([-1.5,-1],[2*sqrt(3)/2,2*sqrt(3)/2],':k','LineWidth',2.5);
plot([-1.5,-1],[0,0],':k','LineWidth',2.5);
plot([-1.5,-1],[-2*sqrt(3)/2,-2*sqrt(3)/2],':k','LineWidth',2.5);

plot([-0.75,-0.5],[-3.5*sqrt(3)/2,-3*sqrt(3)/2],':k','LineWidth',2.5);
plot([0,0.5],[-5*sqrt(3)/2,-5*sqrt(3)/2],':k','LineWidth',2.5);

plot([0.75,0.5],[3.5*sqrt(3)/2,3*sqrt(3)/2],':k','LineWidth',2.5);
plot([0,-0.5],[5*sqrt(3)/2,5*sqrt(3)/2],':k','LineWidth',2.5);

plot([1.5,1],[2*sqrt(3)/2,2*sqrt(3)/2],':k','LineWidth',2.5);
plot([1.5,1],[0,0],':k','LineWidth',2.5);
plot([1.5,1],[-2*sqrt(3)/2,-2*sqrt(3)/2],':k','LineWidth',2.5);

plot([3,2.5],[-5*sqrt(3)/2,-5*sqrt(3)/2],':k','LineWidth',2.5);
plot([2.25,2],[-3.5*sqrt(3)/2,-4*sqrt(3)/2],':k','LineWidth',2.5);

plot([0],[0],'ok','MarkerFace','k','MarkerSize',5);
hold off

%plot states
position=zeros(26,2);
for i=1:3
    position(i,:)=[-2.5+mod(i,2)*0.5,(7-i)*sqrt(3)/2];
end
for i=4:13
    position(i,:)=[-1+mod(i,2)*0.5,(10-i)*sqrt(3)/2];
end
for i=14:26
    position(i,:)=-position(27-i,:);
end

n=2;
hold on
for i=1:26
    a=abs(V0(i,n))^2*100;
    if real(V0(i,n))>0
        plot(position(i,1),position(i,2),'or','MarkerFace','r','MarkerSize',a);
    else
        plot(position(i,1),position(i,2),'ob','MarkerFace','b','MarkerSize',a);
    end
end
hold off
axis off