#include <iostream>
#include <cmath>
#include <limits>
#include <map> 
#include <vector>

const double EPSILON = 0.00001;
const double OFFSET_CHOQUE = 0.0;
const double RECEPTION_RADIUS = 0.5; 
#define PI 3.14159265358979323846

enum Proyeccion { yz, xz, xy };

// ==========================================
// 1. CLASES DE MATRICES
// ==========================================
class matDouble {
public:
    double **a;
    int n, m;

    matDouble() { a = nullptr; n = 0; m = 0; }
    void inicializar(int x, int y) {
        n = x; m = y;
        a = new double*[n];
        for (int i = 0; i < n; i++) {
            a[i] = new double[m];
            for (int j = 0; j < m; j++) a[i][j] = 0.0; 
        }
    }
    ~matDouble() {
        if (a != nullptr) {
            for (int i = 0; i < n; i++) delete[] a[i];
            delete[] a;
        }
    }
};

class matInt {
public:
    int **a;
    int n, m;

    matInt() { a = nullptr; n = 0; m = 0; }
    void inicializar(int x, int y) {
        n = x; m = y;
        a = new int*[n];
        for (int i = 0; i < n; i++) {
            a[i] = new int[m];
            for (int j = 0; j < m; j++) a[i][j] = 0;
        }
    }
    ~matInt() {
        if (a != nullptr) {
            for (int i = 0; i < n; i++) delete[] a[i];
            delete[] a;
        }
    }
};

// ==========================================
// 2. CLASE POINT
// ==========================================
class point {
public:
    double x, y, z;

    point() { x = y = z = 0.0; }
    point(double _x, double _y, double _z) : x(_x), y(_y), z(_z) {}
    point(int val) { x = y = z = (double)val; } 

    point operator *(double s) const { return point(x * s, y * s, z * s); }
    point operator /(double s) const { return point(x / s, y / s, z / s); }
    point operator -(point p) const { return point(x - p.x, y - p.y, z - p.z); }
    point operator +(point p) const { return point(x + p.x, y + p.y, z + p.z); }
};

// ==========================================
// 3. CLASE VECTOR
// ==========================================
class vector {
public:
    double x, y, z;

    vector() { x = y = z = 0.0; }
    vector(double _x, double _y, double _z) : x(_x), y(_y), z(_z) {}
    vector(point p) : x(p.x), y(p.y), z(p.z) {}

    void normalize() {
        double mag = std::sqrt(x*x + y*y + z*z);
        if (mag > EPSILON) {
            x /= mag; y /= mag; z /= mag;
        }
    }

    double Module() const { return std::sqrt(x*x + y*y + z*z); } 
    double modulo() const { return Module(); } 
    
    double operator *(vector v) const { return x*v.x + y*v.y + z*v.z; }
    vector operator -(vector v) const { return vector(x - v.x, y - v.y, z - v.z); }
    vector operator +(vector v) const { return vector(x + v.x, y + v.y, z + v.z); }
    vector operator *(double s) const { return vector(x * s, y * s, z * s); }
    
    vector operator /(vector v) const { return vector(y*v.z - z*v.y, z*v.x - x*v.z, x*v.y - y*v.x); }
};

// ==========================================
// 4. CLASE TRIANGLE
// ==========================================
class triangle {
public:
    point p0, p1, p2, bc; 
    int Projection; 
    double a0;      
    int ID;         
    double alpha;   

    triangle(){
        p0=0; p1=0; p2=0; bc=0;
        Projection=0; a0=0; ID=0; alpha = 0.2; 
    };

    void operator=(triangle t){
        p0=t.p0; p1=t.p1; p2=t.p2; bc=t.bc;
        Projection=t.Projection; a0=t.a0; ID=t.ID; alpha=t.alpha;
    };

    void Centroid(){ bc=(p0+p1+p2)/3.0; };

    double TriangleArea() {
        vector v = vector(p1-p0) / vector(p2-p0); 
        return 0.5 * v.Module();
    };

    void CalculateProjection() {
        vector n = vector(p1-p0) / vector(p2-p0); 
        n.normalize(); 
        n.x=n.x*n.x; n.y=n.y*n.y; n.z=n.z*n.z;

        double x0=p0.x, y0=p0.y, z0=p0.z;
        double x1=p1.x, y1=p1.y, z1=p1.z;
        double x2=p2.x, y2=p2.y, z2=p2.z;

        if((n.x>=n.y)&&(n.x>=n.z)) {                        
            Projection=yz;
            a0=1.0/(-y1*z0+y2*z0+y0*z1-y2*z1-y0*z2+y1*z2 + 0.000001);
        } else if((n.y>=n.x)&&(n.y>=n.z)) {                   
            Projection=xz;
            a0=1.0/(-x1*z0+x2*z0+x0*z1-x2*z1-x0*z2+x1*z2 + 0.000001);
        } else {                                              
            Projection=xy;
            a0=1.0/(-x1*y0+x2*y0+x0*y1-x2*y1-x0*y2+x1*y2 + 0.000001);
        }
    };
};

// ==========================================
// 5. FUNCIÓN INNER 
// ==========================================
bool Inner(point p, triangle t) {
    double a1=0, a2=0, x=p.x, y=p.y, z=p.z;
    double x0=t.p0.x, y0=t.p0.y, z0=t.p0.z;
    double x1=t.p1.x, y1=t.p1.y, z1=t.p1.z;
    double x2=t.p2.x, y2=t.p2.y, z2=t.p2.z;

    if(t.Projection==yz) {                              
        a1=-t.a0*(-y0*z+y2*z+y*z0-y2*z0-y*z2+y0*z2);
        a2=-t.a0*(y0*z-y1*z-y*z0+y1*z0+y*z1-y0*z1);
    } else if(t.Projection==xz) {                              
        a1=-t.a0*(-x0*z+x2*z+x*z0-x2*z0-x*z2+x0*z2);
        a2=-t.a0*(x0*z-x1*z-x*z0+x1*z0+x*z1-x0*z1);
    } else if(t.Projection==xy) {                              
        a1=-t.a0*(-x2*y0+x*y0+x0*y2-x*y2-x0*y+x2*y);
        a2=t.a0*(-x1*y0+x*y0+x0*y1-x*y1-x0*y+x1*y);
    }
    return ((a1+a2<=1.0)&&(a1>=0.0)&&(a2>=0.0));
};

// ==========================================
// 6. ESTRUCTURAS DE COLISIÓN Y FUENTES
// ==========================================
class plane {
public:
    point *p; int NP; vector n;
    triangle *t; int NT;      

    plane() { p = nullptr; t = nullptr; NP = 0; NT = 0; }
    ~plane() { delete[] p; delete[] t; }
};

struct choqueInfo {
    bool existe; int indicePlano; int indiceTriangulo; int idTriangulo;     
    double distancia; point puntoChoque; vector normalPlano; vector vectorReflejo;
    choqueInfo() {
        existe = false; indicePlano = -1; indiceTriangulo = -1; idTriangulo = -1;
        distancia = std::numeric_limits<double>::max();
    }
};

class receptor {
public:
    point p; float *Ei; int nIs;
    receptor() { p = point(0, 0, 0); Ei = nullptr; nIs = 0; }
    ~receptor() { delete[] Ei; }
    
    void inicializarEnergia(int maxUT) {
        nIs = maxUT; Ei = new float[maxUT];
        for (int i = 0; i < maxUT; i++) Ei[i] = 0.0f;
    }
    
    void reception(point Po, vector vi, double distAcumulada, double E) {
        double d; point Pi; vector vd = vector(p - Po); 
        double mag_vi = vi.modulo();
        if (mag_vi < EPSILON) return; 
        vector n = vector(vi.x / mag_vi, vi.y / mag_vi, vi.z / mag_vi) * (-1.0);

        double denominador = n * vi;
        if (std::abs(denominador) < EPSILON) return;
        d = (n * vd) / denominador;
        if (d < 0.0) return;
        
        vector vi_scaled = vi * d;
        Pi = Po + point(vi_scaled.x, vi_scaled.y, vi_scaled.z);
        vd = vector(p - Pi);
        double distAlCentro = vd.modulo();

        if (RECEPTION_RADIUS >= distAlCentro) {
            double tramoLocal = vector(Pi - Po).modulo();
            double distanciaTotal = distAcumulada + tramoLocal;
            int t_unit = std::round(distanciaTotal / 0.4); 

            if (t_unit >= nIs || Ei == nullptr) return;
            double pond = (RECEPTION_RADIUS - distAlCentro) / RECEPTION_RADIUS;
            Ei[t_unit] += pond * E;
        }
    }
};

class source {
public:
    point p; vector *rays; int NRAYS; float E; 
    source() { rays = nullptr; NRAYS = 0; E = 1.0f; }
    ~source() { delete[] rays; }
    
    void createRays(double NumberOfRays) {
        int A[30][3]= {{0,1,0}, {0,2,0}, {0,3,0}, {0,4,0}, {0,5,0},
            {1,6,0}, {2,6,0}, {2,7,0}, {3,7,0}, {3,8,0},
            {4,8,0}, {4,9,0}, {5,9,0}, {5,10,0},{1,10,0},
            {6,11,0},{7,11,0},{8,11,0},{9,11,0},{10,11,0},
            {1,2,0}, {2,3,0}, {3,4,0}, {4,5,0}, {5,1,0},
            {6,7,0}, {7,8,0}, {8,9,0}, {9,10,0},{10,6,0}};
        int T[20][3]= {{0,1,0},   {1,2,0},   {2,3,0},   {3,4,0},   {4,0,0},
            {5,6,-1},  {6,7,0},   {7,8,-1},  {8,9,0},   {9,10,-1},
            {10,11,0}, {11,12,-1},{12,13,0}, {13,14,-1},{14,5,0},
            {15,16,-1},{16,17,-1},{17,18,-1},{18,19,-1},{19,15,-1}};
        int i,j,k,n,m,RAY; double S,R,xB,yB,zB,xC,yC,zC,c[8];
        if(NRAYS>0) delete[] rays;
        n=int(floor(sqrt((NumberOfRays-2)/10)+0.5));
        NRAYS=int(2+10*pow(n,2));
        rays=new vector[NRAYS];
        S=2/sqrt(5); R=(5-sqrt(5))/5;
        rays[0].x=0; rays[0].y=0; rays[0].z=1;
        for(i=1; i<6; i++) {
            rays[i].x=S*cos((PI*i*72)/180); rays[i].y=S*sin((PI*i*72)/180); rays[i].z=1-R;
            rays[i+5].x=S*cos((72*PI*i)/180+(36*PI)/180); rays[i+5].y=S*sin((72*PI*i)/180+(36*PI)/180); rays[i+5].z=R-1;
        }
        rays[11].x=0; rays[11].y=0; rays[11].z=-1; RAY=12;
        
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
// 7. CLASE ROOM Y SIMULACIÓN
// ==========================================
class room {
public:
    plane *P; int NP;
    source *S; int NS;
    receptor *R; int NR;

    matDouble matrizDistancias;
    matInt matrizTiempos;
    matDouble matrizPorcentajes;
    matDouble matrizEspacioTemporal; 
    int MAX_TIEMPO_SIMULACION; 

    std::map<int, int> mapaIDs; 
    std::vector<int> registroIDs; 

    room() { P = nullptr; S = nullptr; R = nullptr; NP = 0; NS = 0; NR = 0; MAX_TIEMPO_SIMULACION = 500;}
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

        registroIDs.resize(N);
        for (int i = 0; i < N; i++) {
            mapaIDs[todosLosTriangulos[i]->ID] = i;
            registroIDs[i] = todosLosTriangulos[i]->ID;
        }

        matrizDistancias.inicializar(N, N);
        matrizTiempos.inicializar(N, N);
        matrizPorcentajes.inicializar(N, N);
        matrizEspacioTemporal.inicializar(N, MAX_TIEMPO_SIMULACION);

        for (int i = 0; i < N; i++) {
            double sumaAngulosSolidos = 0.0;
            for (int j = 0; j < N; j++) {
                if (i == j) continue;

                vector vectorDistancia = vector(todosLosTriangulos[j]->bc - todosLosTriangulos[i]->bc);
                double d = vectorDistancia.modulo();
                matrizDistancias.a[i][j] = d;
                matrizTiempos.a[i][j] = static_cast<int>((d / 340.0) * 1000.0);

                double anguloSolido = (d < EPSILON) ? 0.0 : todosLosTriangulos[j]->TriangleArea() / (d * d);
                matrizPorcentajes.a[i][j] = anguloSolido;
                sumaAngulosSolidos += anguloSolido;
            }
            if (sumaAngulosSolidos > 0.0) {
                for (int j = 0; j < N; j++) {
                    if (i != j) matrizPorcentajes.a[i][j] /= sumaAngulosSolidos;
                }
            }
        }
    }

    choqueInfo calcularChoqueMasCercano(point origen, vector vi) {
        choqueInfo mejorChoque;
        for (int i = 0; i < NP; i++) {
            vector normal_plano = P[i].n;
            normal_plano.normalize();
            double dotProduct = vi * normal_plano;
            if (dotProduct >= 0.0) continue;

            point puntoPlano = P[i].p[0];
            vector vd = vector(puntoPlano - origen);
            double denominador = normal_plano * vi;

            if (std::abs(denominador) < EPSILON) continue;
            double d = (normal_plano * vd) / denominador;
            if (d <= OFFSET_CHOQUE) continue;

            point offsetChoquePoint(vi.x * d, vi.y * d, vi.z * d);
            point puntoChoque = origen + offsetChoquePoint;

            for (int t = 0; t < P[i].NT; t++) {
                if (Inner(puntoChoque, P[i].t[t])) {
                    if (d < mejorChoque.distancia) {
                        mejorChoque.existe = true; mejorChoque.indicePlano = i;
                        mejorChoque.indiceTriangulo = t; mejorChoque.idTriangulo = P[i].t[t].ID;      
                        mejorChoque.distancia = d; mejorChoque.puntoChoque = puntoChoque;
                        mejorChoque.normalPlano = normal_plano;
                        mejorChoque.vectorReflejo = vi - normal_plano * (2.0 * dotProduct);
                    }
                    break; 
                }
            }
        }
        return mejorChoque;
    }

    void rayTracing() {
        double energiaPorRayo = S[0].E / (double)S[0].NRAYS;
        int MAX_REBOTES = 50; 

        for(int i = 0; i < S[0].NRAYS; i++) {
            point origen = S[0].p;
            vector vi = S[0].rays[i];
            double energiaActual = energiaPorRayo; 
            int rebote = 0;
            double distanciaAcumulada = 0.0;
    
            while (rebote < MAX_REBOTES) { 
                for (int r = 0; r < NR; r++) R[r].reception(origen, vi, distanciaAcumulada, energiaActual);

                choqueInfo choque = calcularChoqueMasCercano(origen, vi);
                if (!choque.existe) break; 

                double tramoRecorrido = vector(choque.puntoChoque - origen).modulo();
                distanciaAcumulada += tramoRecorrido;
                int t_unit = std::round(distanciaAcumulada / 0.4); 

                origen = choque.puntoChoque;
                vi = choque.vectorReflejo;

                // MATRIZ ESPACIO-TEMPORAL: E_i * (1 - alpha) * d
                triangle trianguloChocado = P[choque.indicePlano].t[choque.indiceTriangulo];
                double energiaDifusa = energiaActual * (1.0 - trianguloChocado.alpha) * tramoRecorrido;

                if (t_unit < MAX_TIEMPO_SIMULACION) {
                    int filaMatriz = mapaIDs[trianguloChocado.ID];
                    matrizEspacioTemporal.a[filaMatriz][t_unit] += energiaDifusa;
                }

                energiaActual = energiaActual * (1.0 - trianguloChocado.alpha); 
                rebote++;
            }
        }
    }

    void imprimirMatrices() {
        int N = matrizDistancias.n; 
        if (N == 0) return;

        // Establecemos que imprima los 10 primeros
        int limitPrint = (N > 108) ? 108 : N; 
        
        std::cout << "\n=======================================================" << std::endl;
        std::cout << " MATRICES PRECALCULADAS (Mostrando los primeros " << limitPrint << " de " << N << " Triangulos)  " << std::endl;
        std::cout << "=======================================================" << std::endl;

        std::cout << "\n[1] DISTANCIAS (m)\n    ";
        for (int j = 0; j < limitPrint; j++) std::cout << "T[" << registroIDs[j] << "]\t";
        std::cout << "\n";
        for (int i = 0; i < limitPrint; i++) {
            std::cout << "T[" << registroIDs[i]-100 << "]\t";
            for (int j = 0; j < limitPrint; j++) printf("%.2f\t", matrizDistancias.a[i][j]);
            std::cout << "\n";
        }

        std::cout << "\n[2] TIEMPOS DE VUELO (ms)\n    ";
        for (int j = 0; j < limitPrint; j++) std::cout << "T[" << registroIDs[j] << "]\t";
        std::cout << "\n";
        for (int i = 0; i < limitPrint; i++) {
            std::cout << "T[" << registroIDs[i]-100 << "]\t";
            for (int j = 0; j < limitPrint; j++) std::cout << matrizTiempos.a[i][j] << "\t";
            std::cout << "\n";
        }

        std::cout << "\n[3] PORCENTAJES ENERGÉTICOS (Ei)\n    ";
        for (int j = 0; j < limitPrint; j++) std::cout << "T[" << registroIDs[j] << "]\t";
        std::cout << "\n";
        for (int i = 0; i < limitPrint; i++) {
            std::cout << "T[" << registroIDs[i]-100 << "]\t";
            for (int j = 0; j < limitPrint; j++) printf("%.4f\t", matrizPorcentajes.a[i][j]);
            std::cout << "\n";
        }

        std::cout << "\n[4] ESPACIO-TEMPORAL: E_i * (1-alpha) * d (Triangulo vs UT)\n";
        std::cout << "(Mostrando datos de los primeros " << limitPrint << " triangulos)\n";
        for (int i = 0; i < limitPrint; i++) {
            bool impacto = false;
            for (int t = 0; t < matrizEspacioTemporal.m; t++) {
                if (matrizEspacioTemporal.a[i][t] > 0.0) {
                    if (!impacto) { std::cout << "T ID " << registroIDs[i]-100 << " -> "; impacto = true; }
                    printf("UT[%d]:%.2f  ", t, matrizEspacioTemporal.a[i][t]);
                }
            }
            if (impacto) std::cout << "\n";
        }
        std::cout << "=======================================================\n" << std::endl;
    }
};

// ==========================================
// FUNCIÓN AUXILIAR PARA INTERPOLAR CUADRICULA 3x3
// ==========================================
point interpolarPunto(point p0, point p1, point p3, int i, int j) {
    double px = p0.x + (p1.x - p0.x)*(i/3.0) + (p3.x - p0.x)*(j/3.0);
    double py = p0.y + (p1.y - p0.y)*(i/3.0) + (p3.y - p0.y)*(j/3.0);
    double pz = p0.z + (p1.z - p0.z)*(i/3.0) + (p3.z - p0.z)*(j/3.0);
    return point(px, py, pz);
}

// ==========================================
// PROGRAMA PRINCIPAL (108 Triángulos Total)
// ==========================================
int main() {
    room miSala;

    miSala.NS = 1;
    miSala.S = new source[1];
    miSala.S[0].p = point(-1.0, -1.0, 1.0);
    miSala.S[0].E = 120.0; 
    miSala.S[0].createRays(12); // Lanza los 12 rayos del icosaedro

    miSala.NR = 1;
    miSala.R = new receptor[1];
    miSala.R[0].p = point(-1.0, -1.0, -1.0); 
    miSala.R[0].inicializarEnergia(500);    

    miSala.NP = 6;
    miSala.P = new plane[6];

    vector normales[6] = {
        vector(0,0,-1), vector(-1,0,0), vector(0,0,1), 
        vector(1,0,0),  vector(0,-1,0), vector(0,1,0)
    };

    point esquinas[6][4] = {
        {point(-2,-2, 2), point( 2,-2, 2), point( 2, 2, 2), point(-2, 2, 2)}, 
        {point( 2,-2,-2), point( 2, 2,-2), point( 2, 2, 2), point( 2,-2, 2)}, 
        {point(-2,-2,-2), point( 2,-2,-2), point( 2, 2,-2), point(-2, 2,-2)}, 
        {point(-2,-2,-2), point(-2, 2,-2), point(-2, 2, 2), point(-2,-2, 2)}, 
        {point(-2, 2,-2), point( 2, 2,-2), point( 2, 2, 2), point(-2, 2, 2)}, 
        {point(-2,-2,-2), point( 2,-2,-2), point( 2,-2, 2), point(-2,-2, 2)}  
    };

    int idCounter = 100;

    // MOTOR GEOMÉTRICO: Subdivisión de 3x3 (18 Triángulos por pared = 108 total)
    for(int p=0; p<6; p++) {
        miSala.P[p].NP = 4;
        miSala.P[p].p = new point[4]; 
        for(int e=0; e<4; e++) miSala.P[p].p[e] = esquinas[p][e];
        miSala.P[p].n = normales[p];

        miSala.P[p].NT = 18; // 9 cuadrados x 2 = 18 triángulos
        miSala.P[p].t = new triangle[18];
        
        int idx_triangulo = 0;
        
        // Iteramos para crear una cuadrícula de 3x3
        for(int i=0; i<3; i++) {
            for(int j=0; j<3; j++) {
                point sq_p0 = interpolarPunto(esquinas[p][0], esquinas[p][1], esquinas[p][3], i, j);
                point sq_p1 = interpolarPunto(esquinas[p][0], esquinas[p][1], esquinas[p][3], i+1, j);
                point sq_p2 = interpolarPunto(esquinas[p][0], esquinas[p][1], esquinas[p][3], i+1, j+1);
                point sq_p3 = interpolarPunto(esquinas[p][0], esquinas[p][1], esquinas[p][3], i, j+1);

                // Triángulo A del cuadrado (i,j)
                miSala.P[p].t[idx_triangulo].p0 = sq_p0;
                miSala.P[p].t[idx_triangulo].p1 = sq_p1;
                miSala.P[p].t[idx_triangulo].p2 = sq_p2;
                miSala.P[p].t[idx_triangulo].ID = idCounter++;
                miSala.P[p].t[idx_triangulo].alpha = 0.2; 
                idx_triangulo++;

                // Triángulo B del cuadrado (i,j)
                miSala.P[p].t[idx_triangulo].p0 = sq_p0;
                miSala.P[p].t[idx_triangulo].p1 = sq_p2;
                miSala.P[p].t[idx_triangulo].p2 = sq_p3;
                miSala.P[p].t[idx_triangulo].ID = idCounter++;
                miSala.P[p].t[idx_triangulo].alpha = 0.2; 
                idx_triangulo++;
            }
        }
    }

    std::cout << "\n--- 1. INICIANDO PRE-CALCULO (108 Triangulos en total) ---" << std::endl;
    miSala.precalcularMatrices();
    
    std::cout << "\n--- 2. INICIANDO TRAZADO DE RAYOS (Icosaedro) ---" << std::endl;
    miSala.rayTracing(); 

    std::cout << "\n--- 3. IMPRIMIENDO MATRICES GLOBALES ---" << std::endl;
    miSala.imprimirMatrices(); 

    return 0;
}