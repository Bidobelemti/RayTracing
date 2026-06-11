#include <iostream>
#include <cmath>
#include <limits>
#include "raylib.h" 
#include <vector>
const float EPSILON = 0.00001f;
const float OFFSET_CHOQUE = 0.0f;
const float RECEPTION_RADIUS = 0.5f; 
//#define PI 3.14159265358979323846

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

    vector() {
        x = y = z = 0.0f;
    }

    vector(float _x, float _y, float _z) : x(_x), y(_y), z(_z) {}

    vector(Point p) : x(p.x), y(p.y), z(p.z) {}

    void normalize() {
        float mag = std::sqrt(x*x + y*y + z*z);
        if (mag > EPSILON) {
            x /= mag;
            y /= mag;
            z /= mag;
        }
    }

    float modulo() const {
        return std::sqrt(x*x + y*y + z*z);
    }

    double operator *(vector v) const {
        return x*v.x + y*v.y + z*v.z;
    }

    vector operator -(vector v) const {
        return vector(x - v.x, y - v.y, z - v.z);
    }

    vector operator +(vector v) const {
        return vector(x + v.x, y + v.y, z + v.z);
    }

    vector operator *(float s) const {
        return vector(x * s, y * s, z * s);
    }
};

void imprimirVector(vector v) {
    std::cout << "v(" << v.x << ", " << v.y << ", " << v.z << ")";
}

// ==========================================
// 3. CLASE PLANE
// ==========================================
class plane {
public:
    Point *p;
    int NP;
    vector n;

    plane() {
        p = nullptr;
        NP = 0;
    }

    ~plane() {
        delete[] p;
    }
};

// ==========================================
// 4. CLASE SOURCE
// ==========================================
class source {
public:
    Point p;
    vector *rays;
    int NRAYS;
    float E; 

    source() {
        rays = nullptr;
        NRAYS = 0;
        E = 1.0f; 
    }

    ~source() {
        delete[] rays;
    }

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
        NRAYS=int(2+10*pow(n,2)); //
        rays=new vector[NRAYS]; // vector de rayos
        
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
// 5. CLASE RECEPTOR
// ==========================================
class receptor {
public:
    Point p;
    float *Ei;
    int nIs;

    receptor() {
        p = Point(0.0f, 0.0f, 0.0f);
        Ei = nullptr;
        nIs = 0;
    }

    ~receptor() {
        delete[] Ei;
    }

    void inicializarEnergia(int maxRebotes) {
        nIs = maxRebotes;
        Ei = new float[maxRebotes];
        for (int i = 0; i < maxRebotes; i++) Ei[i] = 0.0f;
    }

    void reception(Point Po, vector vi, int t, double E) {
        if (t >= nIs || Ei == nullptr) return;

        double d;
        Point Pi;

        // p - Po da un Point
        vector vd = vector(p - Po); 

        float mag_vi = vi.modulo();
        if (mag_vi < EPSILON) return; 
        vector n = vector(vi.x / mag_vi, vi.y / mag_vi, vi.z / mag_vi) * (-1.0f);

        double denominador = n * vi;
        if (std::abs(denominador) < EPSILON) return;
        d = (n * vd) / denominador;
        if (d < 0.0f) return;
        vector vi_scaled = vi * (float)d;
        
        // Sumamos dos Points utilizando la sobrecarga +
        Pi = Po + Point(vi_scaled.x, vi_scaled.y, vi_scaled.z);

        // De nuevo, aprovechamos tu sobrecarga limpia
        vd = vector(p - Pi);

        d = vd.modulo();

        if (RECEPTION_RADIUS >= d) {
            double pond = (RECEPTION_RADIUS - d) / RECEPTION_RADIUS;
            Ei[t] += pond * E;

            std::cout << "   [RECEPTOR] ENERGÍA RECIBIDA en rebote " << t 
                      << ": " << pond * E << " (Total acumulado: " << Ei[t] << ")" << std::endl;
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
        existe = false;
        indicePlano = -1;
        distancia = std::numeric_limits<float>::max();
    }
};

// ==========================================
// 6. CLASE ROOM Y RUTINA RAYTRACING
// ==========================================
class room {
public:
    plane *P;
    int NP;
    source *S;
    int NS;
    receptor *R;
    int NR;

    // ¡NUEVO! Aquí guardaremos las rutas de todos los rayos para dibujarlas después
    std::vector<std::vector<Point>> rutasRayos;

    room() {
        P = nullptr; S = nullptr; R = nullptr;
        NP = 0; NS = 0; NR = 0;
    }

    ~room() {
        delete[] P; delete[] S; delete[] R;
    }

    choqueInfo calcularChoqueMasCercano(Point origen, vector vi, bool verbose) {
        choqueInfo mejorChoque;

        for (int i = 0; i < NP; i++) {
            vector normal_plano = P[i].n;
            normal_plano.normalize();
            float dotProduct = vi * normal_plano;

            if (dotProduct >= 0.0f) continue;
            if (P[i].p == nullptr || P[i].NP <= 0) continue;

            Point puntoPlano = P[i].p[0];
            vector vd = vector(puntoPlano - origen);
            float denominador = normal_plano * vi;

            if (std::abs(denominador) < EPSILON) continue;

            float d = (normal_plano * vd) / denominador;
            if (d <= OFFSET_CHOQUE) continue;

            Point offsetChoquePoint(vi.x * d, vi.y * d, vi.z * d);
            Point puntoChoque = origen + offsetChoquePoint;
            vector vr = vi - normal_plano * (2.0f * dotProduct);

            if (d < mejorChoque.distancia) {
                mejorChoque.existe = true;
                mejorChoque.indicePlano = i;
                mejorChoque.distancia = d;
                mejorChoque.puntoChoque = puntoChoque;
                mejorChoque.normalPlano = normal_plano;
                mejorChoque.vectorReflejo = vr;
            }
        }
        return mejorChoque;
    }

    void rayTracing(bool verbose) {
        if (NS <= 0 || S == nullptr || S[0].NRAYS <= 0 || S[0].rays == nullptr) {
            std::cout << "Error: No hay fuentes o rayos definidos." << std::endl;
            return;
        }

        std::cout << "Iniciando simulacion matematica..." << std::endl;
        
        float energiaPorRayo = S[0].E / (float)S[0].NRAYS;
        int MAX_REBOTES = R[0].nIs;

        rutasRayos.clear(); // Limpiamos memoria visual previa

        for(int i = 0; i < S[0].NRAYS; i++) {
            Point origen = S[0].p;
            vector vi = S[0].rays[i];
            float energiaActual = energiaPorRayo;
            int rebote = 0;
            
            // ¡NUEVO! Creamos la ruta para ESTE rayo y guardamos su punto de inicio
            std::vector<Point> rutaActual;
            rutaActual.push_back(origen);
    
            while (rebote < MAX_REBOTES) { 
                
                for (int r = 0; r < NR; r++) {
                    if (R != nullptr) R[r].reception(origen, vi, rebote, energiaActual);
                }

                choqueInfo choque = calcularChoqueMasCercano(origen, vi, verbose);

                if (!choque.existe) break; 

                origen = choque.puntoChoque;
                vi = choque.vectorReflejo;

                // ¡NUEVO! Guardamos el punto de choque en la ruta para dibujarlo luego
                rutaActual.push_back(origen);

                Point offset(vi.x * OFFSET_CHOQUE, vi.y * OFFSET_CHOQUE, vi.z * OFFSET_CHOQUE);
                origen = origen + offset;

                energiaActual *= 0.8f; 
                rebote++;
            }
            
            // ¡NUEVO! Guardamos la ruta completa de este rayo en la lista global
            rutasRayos.push_back(rutaActual);
        }

        std::cout << "\n=================================================" << std::endl;
        std::cout << "   REPORTE FINAL DE ENERGIA EN EL RECEPTOR" << std::endl;
        std::cout << "=================================================" << std::endl;
        
        bool recibioAlgo = false;
        for(int t = 0; t < MAX_REBOTES; t++) {
            if(R[0].Ei[t] > 0.0f) {
                std::cout << "Energia TOTAL en rebote [" << t << "]: " << R[0].Ei[t] << std::endl;
                recibioAlgo = true;
            }
        }
        if (!recibioAlgo) std::cout << "No se capto energia." << std::endl;
        std::cout << "=================================================\n" << std::endl;
    }

   // ==========================================
    // NUEVO MÓDULO: VISUALIZACIÓN 3D CON RAYLIB
    // ==========================================
    void visualizarSimulacion() {
        std::cout << "Iniciando visualizador 3D. Cierra la ventana para terminar el programa..." << std::endl;
        
        const int screenWidth = 1000;
        const int screenHeight = 800;
        InitWindow(screenWidth, screenHeight, "Simulador Ray Tracing 3D");

        Camera3D camera = { 0 };
        camera.position = (Vector3){ 6.0f, 5.0f, 6.0f }; // Posicion de la camara
        camera.target = (Vector3){ 0.0f, 0.0f, 0.0f };   // Mirando al centro
        camera.up = (Vector3){ 0.0f, 1.0f, 0.0f };
        camera.fovy = 45.0f;
        camera.projection = CAMERA_PERSPECTIVE;

        SetTargetFPS(60);

        // ¡NUEVO! Paleta de colores para los rayos (soporta hasta 12 colores distintos)
        Color paletaColores[12] = {
            GREEN, BLUE, ORANGE, MAGENTA, LIME, 
            PINK, SKYBLUE, VIOLET, GOLD, BROWN, 
            DARKGREEN, PURPLE
        };

        while (!WindowShouldClose()) {
            
            // ¡MODIFICADO! CAMERA_THIRD_PERSON la mantiene estática pero permite rotarla arrastrando el ratón.
            // Si la quieres 100% congelada, puedes borrar o comentar esta línea.
            UpdateCamera(&camera, CAMERA_THIRD_PERSON);

            BeginDrawing();
                ClearBackground(RAYWHITE);

                BeginMode3D(camera);
                    // 1. Dibujar sala (Malla y bordes)
                    DrawGrid(10, 1.0f);
                    DrawBoundingBox(BoundingBox{(Vector3){-2.0f, -2.0f, -2.0f}, (Vector3){2.0f, 2.0f, 2.0f}}, DARKGRAY);

                    // 2. Dibujar la Fuente (Emisor)
                    if (NS > 0) {
                        DrawSphere((Vector3){S[0].p.x, S[0].p.y, S[0].p.z}, 0.1f, BLACK); // Cambiado a negro para contrastar
                    }

                    // 3. Dibujar el Receptor en Rojo
                    if (NR > 0) {
                        DrawSphere((Vector3){R[0].p.x, R[0].p.y, R[0].p.z}, 0.05f, RED);
                        DrawSphereWires((Vector3){R[0].p.x, R[0].p.y, R[0].p.z}, RECEPTION_RADIUS, 16, 16, Fade(RED, 0.3f));
                    }

                    // 4. ¡MODIFICADO! Dibujar los Rayos con colores distintos
                    for (size_t i = 0; i < rutasRayos.size(); i++) {
                        
                        // Seleccionamos un color de la paleta. Si hay más de 12 rayos, se repiten los colores.
                        Color colorRayo = paletaColores[i % 12];

                        for (size_t j = 0; j < rutasRayos[i].size() - 1; j++) {
                            Point p1 = rutasRayos[i][j];
                            Point p2 = rutasRayos[i][j+1];
                            DrawLine3D((Vector3){p1.x, p1.y, p1.z}, (Vector3){p2.x, p2.y, p2.z}, colorRayo);
                        }
                    }

                EndMode3D();

                DrawFPS(10, 10);
                DrawText("Simulacion 3D - Usa el raton para rotar / Rueda para zoom", 10, 40, 20, DARKGRAY);
            EndDrawing();
        }
        CloseWindow();
    }
};

// ==========================================
// PROGRAMA PRINCIPAL
// ==========================================
int main(int argc, char* argv[]) {
    bool verbose = false;
    if (argc > 1 && std::string(argv[1]) == "-v") verbose = true;

    room miSala;

    // CONFIGURACIÓN DE LA FUENTE
    miSala.NS = 1;
    miSala.S = new source[1];
    miSala.S[0].p = Point(-1.0f, -1.0f, 1.0f);
    miSala.S[0].E = 120.0f;
    miSala.S[0].createRays(12);

    // CONFIGURACIÓN DE LOS RECEPTORES
    miSala.NR = 1;
    miSala.R = new receptor[1];
    miSala.R[0].p = Point(-1.0f, -1.0f, -1.0f); 
    miSala.R[0].inicializarEnergia(4);    

    // CONFIGURACIÓN DE PLANOS (Paredes)
    miSala.NP = 6;
    miSala.P = new plane[6];

    // PLANO 0 -> Pared Z frontal
    miSala.P[0].NP = 4;
    miSala.P[0].p = new Point[4];
    miSala.P[0].p[0] = Point(-2.0f, -2.0f, 2.0f);
    miSala.P[0].p[1] = Point( 2.0f, -2.0f, 2.0f);
    miSala.P[0].p[2] = Point( 2.0f,  2.0f, 2.0f);
    miSala.P[0].p[3] = Point(-2.0f,  2.0f, 2.0f);
    miSala.P[0].n = vector(0.0f, 0.0f, -1.0f);

    // PLANO 1 -> Pared X derecha
    miSala.P[1].NP = 4;
    miSala.P[1].p = new Point[4];
    miSala.P[1].p[0] = Point(2.0f, -2.0f, -2.0f);
    miSala.P[1].p[1] = Point(2.0f,  2.0f, -2.0f);
    miSala.P[1].p[2] = Point(2.0f,  2.0f,  2.0f);
    miSala.P[1].p[3] = Point(2.0f, -2.0f,  2.0f);
    miSala.P[1].n = vector(-1.0f, 0.0f, 0.0f);

    // PLANO 2 -> Pared Z trasera
    miSala.P[2].NP = 4;
    miSala.P[2].p = new Point[4];
    miSala.P[2].p[0] = Point(-2.0f, -2.0f, -2.0f);
    miSala.P[2].p[1] = Point( 2.0f, -2.0f, -2.0f);
    miSala.P[2].p[2] = Point( 2.0f,  2.0f, -2.0f);
    miSala.P[2].p[3] = Point(-2.0f,  2.0f, -2.0f);
    miSala.P[2].n = vector(0.0f, 0.0f, 1.0f);

    // PLANO 3 -> Pared X izquierda
    miSala.P[3].NP = 4;
    miSala.P[3].p = new Point[4];
    miSala.P[3].p[0] = Point(-2.0f, -2.0f, -2.0f);
    miSala.P[3].p[1] = Point(-2.0f,  2.0f, -2.0f);
    miSala.P[3].p[2] = Point(-2.0f,  2.0f,  2.0f);
    miSala.P[3].p[3] = Point(-2.0f, -2.0f,  2.0f);
    miSala.P[3].n = vector(1.0f, 0.0f, 0.0f);

    // ¡NUEVO! PLANO 4 -> TECHO (Ubicado en y = 2, normal mirando hacia abajo: -Y)
    miSala.P[4].NP = 4;
    miSala.P[4].p = new Point[4];
    miSala.P[4].p[0] = Point(-2.0f,  2.0f, -2.0f);
    miSala.P[4].p[1] = Point( 2.0f,  2.0f, -2.0f);
    miSala.P[4].p[2] = Point( 2.0f,  2.0f,  2.0f);
    miSala.P[4].p[3] = Point(-2.0f,  2.0f,  2.0f);
    miSala.P[4].n = vector(0.0f, -1.0f, 0.0f);

    // ¡NUEVO! PLANO 5 -> PISO (Ubicado en y = -2, normal mirando hacia arriba: +Y)
    miSala.P[5].NP = 4;
    miSala.P[5].p = new Point[4];
    miSala.P[5].p[0] = Point(-2.0f, -2.0f, -2.0f);
    miSala.P[5].p[1] = Point( 2.0f, -2.0f, -2.0f);
    miSala.P[5].p[2] = Point( 2.0f, -2.0f,  2.0f);
    miSala.P[5].p[3] = Point(-2.0f, -2.0f,  2.0f);
    miSala.P[5].n = vector(0.0f, 1.0f, 0.0f);

    // 1. Ejecutar matemática pura en consola
    miSala.rayTracing(verbose);

    // 2. ¡NUEVO! Lanzar interfaz visual 3D
    miSala.visualizarSimulacion();

    return 0;
}