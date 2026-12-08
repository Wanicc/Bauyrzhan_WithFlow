function Fn = eval_Fn(t,f,param)
G=param{3};
Fn=zeros(size(t));
for i=1:length(t)
    temp=funct_coupled(t(i),f(i,:),param); 
    Fn(i)=temp(2)+G;
end
end
