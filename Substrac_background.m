function substraction = Substrac_background (neuronalactivity,background)   
%Read table Results with Calcium Transients 

bg_matrix = background{1:end,2:end};
bg_avg = mean(bg_matrix');

Size_neuroactivity = size (neuronalactivity,2);
transients  =  neuronalactivity{1:end,2:Size_neuroactivity};


substraction = zeros (size(transients(:,1:end))); % prelocated

% substrack the background
    for i = 1 : size(transients,2)
        substraction(:,i) = transients(:,i)-bg_avg';
    end

end

%{
num_Cells = size(transients,1);
baseline = zeros(num_Cells,1);

smooth_value = 1;
for i = 1: num_Cells
    transients (i,:) = smooth(transients(i,:),smooth_value);
end

for n_cell = 1:num_Cells
    prc_thresh = prctile(transients(n_cell,:),60);
    baseline(n_cell) = mean(transients(n_cell,transients(n_cell,:) < prc_thresh));
    %Ca_raster_norm(n_cell,:) = (transients(:,n_cell) - baseline) / baseline;
end

Ca_raster_norm = transients-baseline;

X = Ca_raster_norm./baseline;
%}