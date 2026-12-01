
function Var_name = f_read_XML_files(xml_file,name)

    xmlDoc = xmlread(xml_file);
    
    %% First try SubindexedValues (e.g. ZAxis)
    
    nodes = xmlDoc.getElementsByTagName('SubindexedValues');
    
    nameValues = [];
    
    for i = 0:nodes.getLength-1
    
        node = nodes.item(i);
    
        if strcmp(char(node.getAttribute('index')), name)
    
            child = node.getElementsByTagName('SubindexedValue');
    
            if child.getLength > 0
                nameValues(end+1) = str2double( ...
                    char(child.item(0).getAttribute('value')) );
            end
    
        end
    end
    
    if ~isempty(nameValues)
        Var_name = nameValues(end);
        return
    end

%% Try PVStateValue (laserPower, opticalZoom, etc.)

    xmlDoc = xmlread(xml_file);
    
    nodes = xmlDoc.getElementsByTagName('PVStateValue');
    
    for i = 0:nodes.getLength-1
    
        node = nodes.item(i);
    
        if strcmp(char(node.getAttribute('key')), name)
    
            % Case 1: value stored directly in PVStateValue
            directValue = char(node.getAttribute('value'));
    
            if ~isempty(directValue)
                Var_name = str2double(directValue);
                return
            end
    
            % Case 2: value stored in IndexedValue children
            child = node.getElementsByTagName('IndexedValue');
    
            if child.getLength > 0
                Var_name = str2double( ...
                    char(child.item(0).getAttribute('value')) );
                return
            end
        end
    end

Var_name = NaN;

end



