#include <iostream>
#include <cmath>
#include <limits>
#include <vector>

const float EPSILON = 0.00001f;
const float OFFSET_CHOQUE = 0.0f;
const float RECEPTION_RADIUS = 0.5f; 
#define PI 3.14159265358979323846

enum Proyeccion { yz, xz, xy };

// ==========================================
// 1. CLASE POINT
// ==========================================
class Point {
public:
    float x, y, z;

    Point() { x = y = z = 0.0f; }
    Point(float _x, float _y, float _z) : x(_x), y(_y), z(_z) {}
    Point(const Point& other) : x(other.x), y(other.y), z(other.z) {}

    void print() const {
        std::cout << "p(" << x << ", " << y << ", " << z << ")";
    }

    void clear() { x = y = z = 0.0f; }

    Point operator *(float s) const { return Point(x * s, y * s, z * s); }
    Point operator -(Point p) const { return Point(x - p.x, y - p.y, z - p.z); }
    Point operator +(Point p) const { return Point(x + p.x, y + p.y, z + p.z); }

    Point& operator =(const Point& p) {
        x = p.x; y = p.y; z = p.z;
        return *this;
    }
};

// ==========================================
// 2. CLASE VECTOR
// ==========================================
class vector {
public:
    float x, y, z;

    vector() { x = y = z = 0.0f; }
    vector(float _x, float _y, float _z) : x(_x), y(_y), z(_z) {}
    vector(Point p) : x(p.x), y(p.y), z(p.z) {}

    void normalize() {
        float mag = std::sqrt(x*x + y*y + z*z);
        if (mag > EPSILON) {
            x /= mag; y /= mag; z /= mag;
        }
    }

    float modulo() const { return std::sqrt(x*x + y*y + z*z); }
    double operator *(vector v) const { return x*v.x + y*v.y + z*v.z; }
    vector operator -(vector v) const { return vector(x - v.x, y - v.y, z - v.z); }
    vector operator +(vector v) const { return vector(x + v.x, y + v.y, z + v.z); }
    vector operator *(float s) const { return vector(x * s, y * s, z * s); }
    
    vector operator /(vector v) const {
        return vector(y*v.z - z*v.y, z*v.x - x*v.z, x*v.y - y*v.x);
    }
};

void imprimirVector(vector v) {
    std::cout << "v(" << v.x << ", " << v.y << ", " << v.z << ")";
}

// ==========================================
// 3. CLASE TRIANGLE
// ==========================================
class triangle {
public:
    Point p0, p1, p2, bc; 
    int Projection; 
    double a0;      
    int ID;         

    triangle(){
        p0 = Point(0,0,0); p1 = Point(0,0,0); p2 = Point(0,0,0); bc = Point(0,0,0);
        Projection = 0; a0 = 0.0; ID = 0;
    };

    void operator=(triangle t){
        p0 = t.p0; p1 = t.p1; p2 = t.p2; bc = t.bc;
        Projection = t.Projection; a0 = t.a0; ID = t.ID;
    };

    void Clear(){
        p0 = Point(0,0,0); p1 = Point(0,0,0); p2 = Point(0,0,0); bc = Point(0,0,0);
        Projection = 0; a0 = 0.0; ID = 0;
    };

    void Centroid(){
        bc = (p0 + p1 + p2) * (1.0f / 3.0f);
    };

    double TriangleArea() {
        vector v = vector(p1 - p0) / vector(p2 - p0);
        return 0.5 * v.modulo();
    };

    void CalculateProjection() {
        vector n = vector(p1 - p0) / vector(p2 - p0);
        n.normalize(); // Aseguramos la normalización antes de elevar al cuadrado
        n.x = n.x * n.x; n.y = n.y * n.y; n.z = n.z * n.z;
        
        double x0=p0.x, y0=p0.y, z0=p0.z;
        double x1=p1.x, y1=p1.y, z1=p1.z;
        double x2=p2.x, y2=p2.y, z2=p2.z;

        if((n.x >= n.y) && (n.x >= n.z)) {
            Projection = yz;
            a0 = 1.0 / (-y1*z0 + y2*z0 + y0*z1 - y2*z1 - y0*z2 + y1*z2 + 0.000001);
        }
        else if((n.y >= n.x) && (n.y >= n.z)) {
            Projection = xz;
            a0 = 1.0 / (-x1*z0 + x2*z0 + x0*z1 - x2*z1 - x0*z2 + x1*z2 + 0.000001);
        }
        else {
            Projection = xy;
            a0 = 1.0 / (-x1*y0 + x2*y0 + x0*y1 - x2*y1 - x0*y2 + x1*y2 + 0.000001);
        }
    };
};

// ==========================================
// 4. CLASE PLANE
// ==========================================
class plane {
public:
    Point *p;
    int NP;
    vector n;
    triangle *t; 
    int NT;      

    plane() {
        p = nullptr; t = nullptr;
        NP = 0; NT = 0;
    }

    ~plane() {
        delete[] p;
        delete[] t;
    }
};

bool Inner(Point p, triangle t) {
    double a1 = 0, a2 = 0;
    double x = p.x, y = p.y, z = p.z;
    double x0 = t.p0.x, y0 = t.p0.y, z0 = t.p0.z;
    double x1 = t.p1.x, y1 = t.p1.y, z1 = t.p1.z;
    double x2 = t.p2.x, y2 = t.p2.y, z2 = t.p2.z;

    if(t.Projection == yz) {
        a1 = -t.a0 * (-y0*z + y2*z + y*z0 - y2*z0 - y*z2 + y0*z2);
        a2 = -t.a0 * (y0*z - y1*z - y*z0 + y1*z0 + y*z1 - y0*z1);
    }
    if(t.Projection == xz) {
        a1 = -t.a0 * (-x0*z + x2*z + x*z0 - x2*z0 - x*z2 + x0*z2);
        a2 = -t.a0 * (x0*z - x1*z - x*z0 + x1*z0 + x*z1 - x0*z1);
    }
    if(t.Projection == xy) {
        a1 = -t.a0 * (-x2*y0 + x*y0 + x0*y2 - x*y2 - x0*y + x2*y);
        a2 = t.a0 * (-x1*y0 + x*y0 + x0*y1 - x*y1 - x0*y + x1*y);
    }
    return ((a1 + a2 <= 1.0) && (a1 >= 0.0) && (a2 >= 0.0));
}

// ==========================================
// 5. CLASE SOURCE (Icosaedro Puro de 12 Rayos)
// ==========================================
class source {
public:
    Point p;
    vector *rays;
    int NRAYS;
    float E; 

    source() { rays = nullptr; NRAYS = 0; E = 1.0f; }
    ~source() { delete[] rays; }

    void createRays(double NumberOfRays) {
        int A[30][3]= {{0,1,0}, {0,2,0}, {0,3,0}, {0,4,0}, {0,5,0},
            {1,6,0}, {2,6,0}, {2,7,0}, {3,7,0}, {3,8,0},
            {4,8,0}, {4,9,0}, {5,9,0}, {5,10,0},{1,10,0},
            {6,11,0},{7,11,0},{8,11,0},{9,11,0},{10,11,0},
            {1,2,0}, {2,3,0}, {3,4,0}, {4,5,0}, {5,1,0},
            {6,7,0}, {7,8,0}, {8,9,0}, {9,10,0},{10,6,0}
        };
        int T[20][3]= {{0,1,0},   {1,2,0},   {2,3,0},   {3,4,0},   {4,0,0},
            {5,6,-1},  {6,7,0},   {7,8,-1},  {8,9,0},   {9,10,-1},
            {10,11,0}, {11,12,-1},{12,13,0}, {13,14,-1},{14,5,0},
            {15,16,-1},{16,17,-1},{17,18,-1},{18,19,-1},{19,15,-1}
        };
        int i,j,k,n,m,RAY;
        double S,R,xB,yB,zB,xC,yC,zC,c[8];
        
        if(NRAYS>0) delete[] rays;
        
        n=int(floor(sqrt((NumberOfRays-2)/10)+0.5));
        NRAYS=int(2+10*pow(n,2));
        rays=new vector[NRAYS];
        
        S=2/sqrt(5);
        R=(5-sqrt(5))/5;
        rays[0].x=0; rays[0].y=0; rays[0].z=1;
        
        for(i=1; i<6; i++) {
            rays[i].x=S*cos((PI*i*72)/180);
            rays[i].y=S*sin((PI*i*72)/180);
            rays[i].z=1-R;
            rays[i+5].x=S*cos((72*PI*i)/180+(36*PI)/180);
            rays[i+5].y=S*sin((72*PI*i)/180+(36*PI)/180);
            rays[i+5].z=R-1;
        }
        rays[11].x=0; rays[11].y=0; rays[11].z=-1;
        RAY=12;
        
        for(j=0; j<30; j++) {
            A[j][2]=RAY;
            xB=rays[A[j][0]].x; yB=rays[A[j][0]].y; zB=rays[A[j][0]].z;
            xC=rays[A[j][1]].x; yC=rays[A[j][1]].y; zC=rays[A[j][1]].z;
            
            c[0]=pow(xC,2)*(pow(yB,2)+pow(zB,2))+pow(yC*zB-yB*zC,2)-2*xB*xC*(yB*yC+zB*zC)+pow(xB,2)*(pow(yC,2)+pow(zC,2));
            c[1]=acos(xB*xC+yB*yC+zB*zC);
            c[2]=-xC*(yB*yC+zB*zC)+xB*(pow(yC,2)+pow(zC,2));
            c[3]=xC*(pow(yB,2)+pow(zB,2))-xB*(yB*yC+zB*zC);
            c[4]=pow(xC,2)*yB-xB*xC*yC+zC*(-yC*zB+yB*zC);
            c[5]=-xB*xC*yB+pow(xB,2)*yC+zB*(yC*zB-yB*zC);
            c[6]=pow(xC,2)*zB-xB*xC*zC+yC*(yC*zB-yB*zC);
            c[7]=-xB*xC*zB+pow(xB,2)*zC+yB*(-yC*zB+yB*zC);
            
            for(i=1; i<n; i++) {
                rays[RAY].x=(c[2]*cos(i*c[1]/n)+c[3]*cos((n-i)*c[1]/n))/c[0];
                rays[RAY].y=(c[4]*cos(i*c[1]/n)+c[5]*cos((n-i)*c[1]/n))/c[0];
                rays[RAY].z=(c[6]*cos(i*c[1]/n)+c[7]*cos((n-i)*c[1]/n))/c[0];
                RAY++;
            }
        }
        
        for(k=0; k<20; k++) {
            for(j=1; j<n; j++) {
                xB=rays[A[T[k][0]][2]+j-1].x; yB=rays[A[T[k][0]][2]+j-1].y; zB=rays[A[T[k][0]][2]+j-1].z;
                xC=rays[A[T[k][1]][2]+j-1].x; yC=rays[A[T[k][1]][2]+j-1].y; zC=rays[A[T[k][1]][2]+j-1].z;
                
                c[0]=pow(xC,2)*(pow(yB,2)+pow(zB,2))+pow(yC*zB-yB*zC,2)-2*xB*xC*(yB*yC+zB*zC)+pow(xB,2)*(pow(yC,2)+pow(zC,2));
                c[1]=acos(xB*xC+yB*yC+zB*zC);
                c[2]=-xC*(yB*yC+zB*zC)+xB*(pow(yC,2)+pow(zC,2));
                c[3]=xC*(pow(yB,2)+pow(zB,2))-xB*(yB*yC+zB*zC);
                c[4]=pow(xC,2)*yB-xB*xC*yC+zC*(-yC*zB+yB*zC);
                c[5]=-xB*xC*yB+pow(xB,2)*yC+zB*(yC*zB-yB*zC);
                c[6]=pow(xC,2)*zB-xB*xC*zC+yC*(yC*zB-yB*zC);
                c[7]=-xB*xC*zB+pow(xB,2)*zC+yB*(-yC*zB+yB*zC);
                
                if(T[k][2]==0) m=j; else m=n-j;
                
                for(i=1; i<m; i++) {
                    rays[RAY].x=(c[2]*cos(i*c[1]/m)+c[3]*cos((m-i)*c[1]/m))/c[0];
                    rays[RAY].y=(c[4]*cos(i*c[1]/m)+c[5]*cos((m-i)*c[1]/m))/c[0];
                    rays[RAY].z=(c[6]*cos(i*c[1]/m)+c[7]*cos((m-i)*c[1]/m))/c[0];
                    RAY++;
                }
            }
        }
    }
};

// ==========================================
// 6. CLASE RECEPTOR
// ==========================================
class receptor {
public:
    Point p;
    float *Ei;
    int nIs;

    receptor() { p = Point(0.0f, 0.0f, 0.0f); Ei = nullptr; nIs = 0; }
    ~receptor() { delete[] Ei; }

    void inicializarEnergia(int maxUnidadesTiempo) {
        nIs = maxUnidadesTiempo;
        Ei = new float[maxUnidadesTiempo];
        for (int i = 0; i < maxUnidadesTiempo; i++) Ei[i] = 0.0f;
    }

    void reception(Point Po, vector vi, float distAcumulada, double E) {
        double d;
        Point Pi;
        vector vd = vector(p - Po); 
        float mag_vi = vi.modulo();
        if (mag_vi < EPSILON) return; 
        vector n = vector(vi.x / mag_vi, vi.y / mag_vi, vi.z / mag_vi) * (-1.0f);

        double denominador = n * vi;
        if (std::abs(denominador) < EPSILON) return;
        d = (n * vd) / denominador;
        if (d < 0.0f) return;
        
        vector vi_scaled = vi * (float)d;
        Pi = Po + Point(vi_scaled.x, vi_scaled.y, vi_scaled.z);
        vd = vector(p - Pi);
        float distAlCentro = vd.modulo();

        if (RECEPTION_RADIUS >= distAlCentro) {
            float tramoLocal = vector(Pi - Po).modulo();
            float distanciaTotal = distAcumulada + tramoLocal;
            int t_unit = std::round(distanciaTotal / 0.4f); 

            if (t_unit >= nIs || Ei == nullptr) return;

            double pond = (RECEPTION_RADIUS - distAlCentro) / RECEPTION_RADIUS;
            Ei[t_unit] += pond * E;

            std::cout << "   [RECEPTOR] IMPACTO EN UT [" << t_unit 
                      << "] -> +" << pond * E << " (Total acumulado: " << Ei[t_unit] << ")" << std::endl;
        }
    }
};

struct choqueInfo {
    bool existe;
    int indicePlano;
    float distancia;
    Point puntoChoque;
    vector normalPlano;
    vector vectorReflejo;
    choqueInfo() {
        existe = false; indicePlano = -1;
        distancia = std::numeric_limits<float>::max();
    }
};

// ==========================================
// 7. CLASE ROOM
// ==========================================
class room {
public:
    plane *P;
    int NP;
    source *S;
    int NS;
    receptor *R;
    int NR;

    std::vector<std::vector<float>> matrizDistancias;
    std::vector<std::vector<int>> matrizTiempos;
    std::vector<std::vector<float>> matrizPorcentajes;

    room() { P = nullptr; S = nullptr; R = nullptr; NP = 0; NS = 0; NR = 0; }
    ~room() { delete[] P; delete[] S; delete[] R; }

    void precalcularMatrices() {
        std::vector<triangle*> todosLosTriangulos;
        for (int p = 0; p < NP; p++) {
            for (int t = 0; t < P[p].NT; t++) { 
                P[p].t[t].Centroid(); 
                P[p].t[t].CalculateProjection();
                todosLosTriangulos.push_back(&P[p].t[t]);
            }
        }

        int N = todosLosTriangulos.size();
        if (N == 0) return;

        matrizDistancias.resize(N, std::vector<float>(N, 0.0f));
        matrizTiempos.resize(N, std::vector<int>(N, 0));
        matrizPorcentajes.resize(N, std::vector<float>(N, 0.0f));

        for (int i = 0; i < N; i++) {
            float sumaAngulosSolidos = 0.0f;
            for (int j = 0; j < N; j++) {
                if (i == j) continue;

                vector vectorDistancia = vector(todosLosTriangulos[j]->bc - todosLosTriangulos[i]->bc);
                float d = vectorDistancia.modulo();
                matrizDistancias[i][j] = d;

                float t_segundos = d / 340.0f;
                matrizTiempos[i][j] = static_cast<int>(t_segundos * 1000.0f);

                float anguloSolido = calcularAnguloSolido(todosLosTriangulos[i], todosLosTriangulos[j], d);
                matrizPorcentajes[i][j] = anguloSolido;
                sumaAngulosSolidos += anguloSolido;
            }

            if (sumaAngulosSolidos > 0.0f) {
                for (int j = 0; j < N; j++) {
                    if (i != j) matrizPorcentajes[i][j] /= sumaAngulosSolidos;
                }
            }
        }
        std::cout << "Precalculo completado para los " << N << " triangulos de las 6 caras.\n";
    }

    float calcularAnguloSolido(triangle* tOrigen, triangle* tDestino, float d) {
        if (d < EPSILON) return 0.0f;
        return tDestino->TriangleArea() / (d * d); 
    }

    void imprimirMatrices() {
        int N = matrizDistancias.size();
        if (N == 0) return;

        std::cout << "\n=====================================================================" << std::endl;
        std::cout << "         VISUALIZACIÓN DE MATRICES DE PRE-CÁLCULO (N = 12)           " << std::endl;
        std::cout << "=====================================================================" << std::endl;

        // --- 1. MATRIZ DE DISTANCIAS ---
        std::cout << "\n[1] MATRIZ DE DISTANCIAS ENTRE BARICENTROS (Metros - Simétrica):\n    ";
        for (int j = 0; j < N; j++) std::cout << "T[" << j << "]\t";
        std::cout << "\n";
        for (int i = 0; i < N; i++) {
            std::cout << "T[" << i << "]\t";
            for (int j = 0; j < N; j++) {
                printf("%.2f\t", matrizDistancias[i][j]);
            }
            std::cout << "\n";
        }

        // --- 2. MATRIZ DE TIEMPOS DE VUELO ---
        std::cout << "\n[2] MATRIZ DE TIEMPOS DE VUELO (Milisegundos - int(t)*1000):\n    ";
        for (int j = 0; j < N; j++) std::cout << "T[" << j << "]\t";
        std::cout << "\n";
        for (int i = 0; i < N; i++) {
            std::cout << "T[" << i << "]\t";
            for (int j = 0; j < N; j++) {
                std::cout << matrizTiempos[i][j] << "\t";
            }
            std::cout << "\n";
        }

        // --- 3. MATRIZ DE PORCENTAJES ENERGÉTICOS ---
        std::cout << "\n[3] MATRIZ DE PORCENTAJES (Ángulo Sólido / Suma Total - NO Simétrica):\n    ";
        for (int j = 0; j < N; j++) std::cout << "T[" << j << "]\t";
        std::cout << "\n";
        for (int i = 0; i < N; i++) {
            std::cout << "T[" << i << "]\t";
            for (int j = 0; j < N; j++) {
                // Usamos %.4f para ver el factor de forma/porcentaje con buena precisión
                printf("%.4f\t", matrizPorcentajes[i][j]);
            }
            std::cout << "\n";
        }
        std::cout << "=====================================================================\n" << std::endl;
    }

    choqueInfo calcularChoqueMasCercano(Point origen, vector vi, bool verbose) {
        choqueInfo mejorChoque;

        for (int i = 0; i < NP; i++) {
            vector normal_plano = P[i].n;
            normal_plano.normalize();
            float dotProduct = vi * normal_plano;

            if (dotProduct >= 0.0f) continue;

            Point puntoPlano = P[i].p[0];
            vector vd = vector(puntoPlano - origen);
            float denominador = normal_plano * vi;

            if (std::abs(denominador) < EPSILON) continue;

            float d = (normal_plano * vd) / denominador;
            if (d <= OFFSET_CHOQUE) continue;

            Point offsetChoquePoint(vi.x * d, vi.y * d, vi.z * d);
            Point puntoChoque = origen + offsetChoquePoint;

            for (int t = 0; t < P[i].NT; t++) {
                if (Inner(puntoChoque, P[i].t[t])) {
                    if (d < mejorChoque.distancia) {
                        mejorChoque.existe = true;
                        mejorChoque.indicePlano = i;
                        mejorChoque.distancia = d;
                        mejorChoque.puntoChoque = puntoChoque;
                        mejorChoque.normalPlano = normal_plano;
                        mejorChoque.vectorReflejo = vi - normal_plano * (2.0f * dotProduct);
                    }
                    break; 
                }
            }
        }
        return mejorChoque;
    }

    void rayTracing(bool verbose) {
        std::cout << "\nIniciando Ray Tracing..." << std::endl;
        float energiaPorRayo = S[0].E / (float)S[0].NRAYS;
        int MAX_REBOTES = 50; 

        for(int i = 0; i < S[0].NRAYS; i++) {
            Point origen = S[0].p;
            vector vi = S[0].rays[i];
            float energiaActual = energiaPorRayo; 
            int rebote = 0;
            float distanciaAcumulada = 0.0f;
    
            while (rebote < MAX_REBOTES) { 
                for (int r = 0; r < NR; r++) {
                    if (R != nullptr) R[r].reception(origen, vi, distanciaAcumulada, energiaActual);
                }

                choqueInfo choque = calcularChoqueMasCercano(origen, vi, verbose);
                if (!choque.existe) break; 

                float tramoRecorrido = vector(choque.puntoChoque - origen).modulo();
                distanciaAcumulada += tramoRecorrido;

                origen = choque.puntoChoque;
                vi = choque.vectorReflejo;

                Point offset(vi.x * OFFSET_CHOQUE, vi.y * OFFSET_CHOQUE, vi.z * OFFSET_CHOQUE);
                origen = origen + offset;
                
                //Disminución del 20% tras cada choque con la pared
                energiaActual *= 0.8f; 
                rebote++;
            }
        }

        std::cout << "\n=================================================" << std::endl;
        std::cout << "   REPORTE FINAL DE ENERGIA EN EL TIEMPO" << std::endl;
        std::cout << "=================================================" << std::endl;
        for(int t = 0; t < R[0].nIs; t++) {
            if(R[0].Ei[t] > 0.0f) {
                std::cout << "Energia Acumulada Total en UT [" << t << "]: " << R[0].Ei[t] << std::endl;
            }
        }
    }
};

// ==========================================
// PROGRAMA PRINCIPAL (6 Caras del Cubo Cerrado divididas en Triángulos)
// ==========================================
int main() {
    room miSala;

    miSala.NS = 1;
    miSala.S = new source[1];
    miSala.S[0].p = Point(-1.0f, -1.0f, 1.0f);
    miSala.S[0].E = 120.0f; 
    miSala.S[0].createRays(12); // Lanza los 12 rayos puros del icosaedro

    miSala.NR = 1;
    miSala.R = new receptor[1];
    miSala.R[0].p = Point(-1.0f, -1.0f, -1.0f); 
    miSala.R[0].inicializarEnergia(500);    

    // SE CONFIGURAN LAS 6 PAREDES DEL CUBO CERRADO (De -2 a 2)
    miSala.NP = 6;
    miSala.P = new plane[6];

    // Vectores normales de las 6 caras
    vector normales[6] = {
        vector(0,0,-1), vector(-1,0,0), vector(0,0,1), 
        vector(1,0,0),  vector(0,-1,0), vector(0,1,0)
    };

    // Coordenadas de las 4 esquinas para cada una de las 6 caras
    Point esquinas[6][4] = {
        {Point(-2,-2, 2), Point( 2,-2, 2), Point( 2, 2, 2), Point(-2, 2, 2)}, // Z Frontal
        {Point( 2,-2,-2), Point( 2, 2,-2), Point( 2, 2, 2), Point( 2,-2, 2)}, // X Derecha
        {Point(-2,-2,-2), Point( 2,-2,-2), Point( 2, 2,-2), Point(-2, 2,-2)}, // Z Trasera
        {Point(-2,-2,-2), Point(-2, 2,-2), Point(-2, 2, 2), Point(-2,-2, 2)}, // X Izquierda
        {Point(-2, 2,-2), Point( 2, 2,-2), Point( 2, 2, 2), Point(-2, 2, 2)}, // Techo
        {Point(-2,-2,-2), Point( 2,-2,-2), Point( 2,-2, 2), Point(-2,-2, 2)}  // Piso
    };

    // Mapeamos dinámicamente las 6 caras y dividimos cada una en 2 triángulos (Total = 12)
    int idCounter = 100;
    for(int p=0; p<6; p++) {
        miSala.P[p].NP = 4;
        miSala.P[p].p = new Point[4];
        for(int e=0; e<4; e++) miSala.P[p].p[e] = esquinas[p][e];
        miSala.P[p].n = normales[p];

        miSala.P[p].NT = 2;
        miSala.P[p].t = new triangle[2];
        
        // Triángulo A de la pared
        miSala.P[p].t[0].p0 = esquinas[p][0];
        miSala.P[p].t[0].p1 = esquinas[p][1];
        miSala.P[p].t[0].p2 = esquinas[p][2];
        miSala.P[p].t[0].ID = idCounter++;

        // Triángulo B de la pared
        miSala.P[p].t[1].p0 = esquinas[p][0];
        miSala.P[p].t[1].p1 = esquinas[p][2];
        miSala.P[p].t[1].p2 = esquinas[p][3];
        miSala.P[p].t[1].ID = idCounter++;
    }

    // Ejecución total
    miSala.precalcularMatrices();
    miSala.imprimirMatrices(); // Imprimirá una cuadrícula limpia de 12x12
    miSala.rayTracing(false);

    return 0;
}