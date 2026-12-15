function [r] = zigzagposition(centers)
%output position of corners for hexagons in zigzag like-ribbon
q=linspace(0,2*pi,7)+pi/6;
[m,~]=size(centers);
R=zeros(6*m,2);
for i=1:m
    for j=1:6
        R(6*(i-1)+j,:)=centers(i,:)+[cos(q(j)),sin(q(j))];
    end
end
rankR=R(:,1)-R(:,2)/100;
[~,index]=sort(rankR);
r=zeros(6*m,2);
pointsN=1;
r(1,:)=R(index(1),:);
for i=2:6*m
    d=R(index(i),:)-r(pointsN,:);
    d=sqrt(d(1)^2+d(2)^2);
    if d>0.5
        r(pointsN+1,:)=R(index(i),:);
        pointsN=pointsN+1;
    end
end
r=r(1:pointsN,:);
end

