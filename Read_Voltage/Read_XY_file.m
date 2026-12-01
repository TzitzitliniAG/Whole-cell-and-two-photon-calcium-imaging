function coordinates_prop = read_XY_file(filename)

        XYdata = readtable(filename);
        x = XYdata.X;
        y = XYdata.Y;
        cell_diameter = XYdata.Width(1);
        xy = [x, y];

coordinates_prop.XY = xy;
coordinates_prop.cell_diameter = cell_diameter;
end