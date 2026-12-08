function Fn = eval_Fn(t,f,param)
Bo=param{3};
Fn=zeros(size(t));
for i=1:length(t)
    temp=funct_coupled(t(i),f(i,:),param); 
    Fn(i)=temp(2)+Bo;
end
end
