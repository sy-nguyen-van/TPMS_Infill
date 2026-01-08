#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <Eigen/Dense>

using namespace std;
using namespace Eigen;

// Simple STL writer
void writeSTL(const string& filename, const vector<Vector3d>& vertices, const vector<Vector3i>& faces) {
    ofstream stl(filename);
    stl << "solid TPMS\n";
    for (auto& face : faces) {
        Vector3d v0 = vertices[face[0]];
        Vector3d v1 = vertices[face[1]];
        Vector3d v2 = vertices[face[2]];
        Vector3d normal = (v1 - v0).cross(v2 - v0).normalized();
        stl << " facet normal " << normal[0] << " " << normal[1] << " " << normal[2] << "\n";
        stl << "  outer loop\n";
        stl << "   vertex " << v0[0] << " " << v0[1] << " " << v0[2] << "\n";
        stl << "   vertex " << v1[0] << " " << v1[1] << " " << v1[2] << "\n";
        stl << "   vertex " << v2[0] << " " << v2[1] << " " << v2[2] << "\n";
        stl << "  endloop\n";
        stl << " endfacet\n";
    }
    stl << "endsolid TPMS\n";
}

// Simple nearest-neighbor interpolation
double interpolateThickness(const vector<Vector4d>& points, const Vector3d& p) {
    double minDist = 1e9;
    double thickness = 0.0;
    for (auto& pt : points) {
        double d = (p - pt.head<3>()).squaredNorm();
        if (d < minDist) {
            minDist = d;
            thickness = pt[3];
        }
    }
    return thickness;
}

int main() {
    string folder = "CSV_Files";
    string TPMS = "Gyroid";
    int number_X = 500, number_Y = 200, number_Z = 200;
    double min_thick = 0.05, tol_thickness = 0.05;
    double Size = 5.0;

    // ===== Load CSV data =====
    string fileName = folder + "/" + TPMS + "_Size_" + to_string(Size) + ".csv";
    ifstream file(fileName);
    vector<Vector4d> data;

    double x, y, z, v;
    while (file >> x >> y >> z >> v) {
        data.push_back(Vector4d(x, y, z, v));
    }

    // Mirror along x-axis
    size_t original_size = data.size();
    for (size_t i = 0; i < original_size; ++i) {
        Vector4d mirrored = data[i];
        mirrored[0] *= -1;
        data.push_back(mirrored);
    }

    // Adjust small thickness values
    for (auto& pt : data) {
        if (pt[3] < min_thick) pt[3] += tol_thickness;
    }

    // Determine domain
    double L = abs(data[0][1] - data[1][1]);
    double x_min = data[0][0] - 0.5*L;
    double x_max = data[0][0] + 0.5*L;
    double y_min = data[0][1] - 0.5*L;
    double y_max = data[0][1] + 0.5*L;
    double z_min = data[0][2] - 0.5*L;
    double z_max = data[0][2] + 0.5*L;

    // Generate grids
    vector<double> XX(number_X), YY(number_Y), ZZ(number_Z);
    for (int i = 0; i < number_X; ++i) XX[i] = x_min + i*(x_max-x_min)/(number_X-1);
    for (int i = 0; i < number_Y; ++i) YY[i] = y_min + i*(y_max-y_min)/(number_Y-1);
    for (int i = 0; i < number_Z; ++i) ZZ[i] = z_min + i*(z_max-z_min)/(number_Z-1);

    // Compute TPMS function + thickness
    vector<Vector3d> vertices;
    vector<Vector3i> faces;
    for (int ix = 0; ix < number_X; ++ix) {
        for (int iy = 0; iy < number_Y; ++iy) {
            for (int iz = 0; iz < number_Z; ++iz) {
                double vx = XX[ix], vy = YY[iy], vz = ZZ[iz];
                double tpms = sin(2*M_PI*vx/L)*cos(2*M_PI*vy/L)
                            + sin(2*M_PI*vz/L)*cos(2*M_PI*vx/L)
                            + sin(2*M_PI*vy/L)*cos(2*M_PI*vz/L);
                double thick = interpolateThickness(data, Vector3d(vx, vy, vz));
                double Cq = thick / 0.198;
                double ff = (tpms + Cq)*(tpms - Cq);

                if (abs(ff) < 1e-3) { // iso-surface approx
                    vertices.push_back(Vector3d(vx, vy, vz));
                }
            }
        }
    }

    // Simple face generation (could use marching cubes for real meshes)
    for (size_t i = 0; i+2 < vertices.size(); i+=3) {
        faces.push_back(Vector3i(i, i+1, i+2));
    }

    writeSTL(folder + "/" + TPMS + "_Size_" + to_string(Size) + ".stl", vertices, faces);

    cout << "STL file exported!" << endl;
    return 0;
}
