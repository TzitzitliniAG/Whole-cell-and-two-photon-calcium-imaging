function [frames,Hz] = Get_Hertz (matrix,max_matrix)

Hz = zeros(max_matrix,1);
frames = zeros(max_matrix,1);

for j = 1:max_matrix

    for k = 1 : size(matrix,2)
    x = matrix (1,k);
    minVal = j-1;
    maxVal = j;
   
    if x > minVal && x <= maxVal
    matrix(3,k) = 1;
    else
    matrix(3,k) = 0; 
    
    select_ones = matrix(:,matrix(3,:) == 1);
    frames(j,1) = sum ( select_ones(3,:));
    Hz(j,1) = sum (select_ones(2,:));      
    end  
    end
end