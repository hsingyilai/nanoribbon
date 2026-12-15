centers=zeros(27,2);
for i=1:5
    centers(i,:)=[-3,(3-i)*sqrt(3)];
end
for i=6:11
    centers(i,:)=[-1.5,(8-i)*sqrt(3)+sqrt(3)/2];
end
for i=12:16
    centers(i,2)=centers(i-11,2);
end
for i=17:22
    centers(i,:)=[-centers(i-11,1),centers(i-11,2)];
end
for i=23:27
    centers(i,:)=[-centers(i-22,1),centers(i-22,2)];
end
armchairhexagon(centers);
