// Ce fichier utilise C23 : nullptr, constexpr, auto, typeof, static_assert sans message,
// bool/true/false/alignas natifs (plus de <stdbool.h> ni <stdalign.h>), initialiseur {},
// séparateurs de chiffres 4'000, [[maybe_unused]], <stdckdint.h> et surtout [[nodiscard]].
//
// [[nodiscard]] : le compilateur avertit si on ignore la valeur retournée par la fonction.
// Pour ignorer VOLONTAIREMENT un résultat, on écrit (void)appel(...) (valide en C23).
// [[nodiscard("texte")]] ajoute un message affiché dans l'avertissement.
//
// gcc-mp-15 -std=c23 -mtune=native -O3 -Wformat=2 -Wstrict-overflow=2 -Wshadow -Wcast-qual -Wcast-align -Wpointer-arith -Wvla -Wpedantic -Warith-conversion -Wconversion -Wfloat-conversion -Wsign-conversion -Wnull-dereference -Wmissing-prototypes -Wstrict-prototypes -Wmissing-declarations -Wall -Wextra -Werror -fanalyzer pointeurs.c -o pointeurs

// Avec GDB ou DDD il faudra ajouter -fno-omit-frame-pointer -Og -g3 -fstack-protector -fsanitize=address,undefined

// -fsanitize-recover
// -fsanitize=address
// -fsanitize=undefined
// -fsanitize=thread
// -fsanitize=memory
// -fprofile-generate
// -fprofile-use
// -fopt-info-missed
// -fopt-info-note-missed
// -fdump-tree-vect-details
// -ftree-vectorizer-verbose=2
// -fopt-info-vec
// -ffunction-sections -fdata-sections pour diminuer la taille (-Os ?)

// -Wunsafe-loop-optimizations

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <stdckdint.h>
#include <stdint.h>
#include <signal.h>   // sig_atomic_t, signal, raise
#include <time.h>
#include <limits.h>
#include <math.h>


typedef struct Node {
    int value;
    struct Node *next;
} Node;

typedef struct {
    double x, y;
} Point;

static_assert(sizeof(Point) == 2 * sizeof(double));   // C23 : le message est facultatif
static_assert(alignof(Point) == alignof(double));   // Point est aligné comme un double
static_assert(sizeof(nullptr_t) == sizeof(char *), "nullptr_t a la taille d'un pointeur");

typedef struct {
    double *data;
    size_t n;
} Vector;

typedef struct {
    int data[2][3];   // tableau 2D à taille fixe
    size_t rows, cols;
} MatrixFixed;

typedef struct {
    int **data; // pointeur vers tableau de pointeurs (lignes)
    size_t rows, cols;
} MatrixDynamic;

typedef struct {
    int fixed[2][3]; // tableau 2D fixe
    int **dynamic;   // tableau dynamique de pointeurs (lignes)
    size_t dyn_rows;
    size_t dyn_cols;
} MatrixHybrid;

typedef struct {
    int *data;
    size_t size, cap;
} IntArray;


// Passage par valeur : la fonction reçoit une copie, l'original n'est pas modifié
static void modify_by_value([[maybe_unused]] Point p) {
    p.x = 1.41;
    p.y = 1.73;
    // p est une copie : la modification est donc perdue.
}

// Passage par pointeur : la fonction reçoit l'adresse, l'original est modifié
static void modify_by_pointer(Point *p) {
    if (p) {
        p->x = 3.14;
        p->y = 2.71;
    }
}

// Passage par pointeur de pointeur : permet de modifier le pointeur lui-même
static void reassign_pointer(Point **pp, Point *new_target) {
    if (pp)
        *pp = new_target;
}

static void section_1_variable_et_passage() {
    printf("\n@@@@ 1 - VARIABLE, ADRESSE, PASSAGE @@@@\n");
    Point a = { 1.0, 2.0 };
    Point b = { 10.0, 20.0 };

    printf("\ta = (%.2f, %.2f)\n", a.x, a.y);
    printf("\tb = (%.2f, %.2f)\n", b.x, b.y);

    modify_by_value(a);
    printf("\tAprès modify_by_value(a) : a = (%.2f, %.2f)\n", a.x, a.y);

    modify_by_pointer(&a);
    printf("\tAprès modify_by_pointer(&a) : a = (%.2f, %.2f)\n", a.x, a.y);

    Point *ptr = &b;
    reassign_pointer(&ptr, &a);
    printf("\tAprès reassign_pointer(&ptr, &a) : *ptr = (%.2f, %.2f)\n", ptr->x, ptr->y);
}

static void section_2_pointeurs_multiples() {
    printf("\n@@@@ 2 - POINTEURS MULTIPLES @@@@\n");
    int x = 2026;
    int *p1 = &x;
    int **p2 = &p1;
    int ***p3 = &p2;

    printf("\tx\t\t= %d\n", x);
    printf("\t*p1 (p1 = &x)\t= %d\n", *p1);
    printf("\t**p2 (p2 = &p1)\t= %d\n", **p2);
    printf("\t***p3 (p3 = &p2)\t= %d\n", ***p3);
}

// volatile : ne rend PAS les accès atomiques entre threads (pour cela voir _Atomic).
static volatile sig_atomic_t drapeau_signal = 0;

static void sur_signal([[maybe_unused]] int numero) {
    drapeau_signal = 1;
}

static void section_3_const() {
    printf("\n@@@@ 3 - POINTEURS ET CONST @@@@\n");
    int x = 10;
    int y = 20;

    const int *p_to_const = &x; // *p non modifiable, p modifiable
    p_to_const = &y;
    printf("\tp_to_const pointe vers y : %d\n", *p_to_const);

    int *const const_ptr = &x; // p non modifiable, *p modifiable
    *const_ptr = 15;
    printf("\t*const_ptr              : %d\n", *const_ptr);

    const int *const cpc = &x; // ni p ni *p modifiables
    printf("\t*cpc                    : %d\n", *cpc);

 // typeof_unqual donne le type SANS const/volatile (typeof les conserve)
    const int figee = 7;
    typeof_unqual(figee) copie = figee;
    copie++;
    printf("\ttypeof_unqual(figee) copie = %d (figee = %d)\n", copie, figee);

 // const volatile : lecture seule, mais la valeur peut changer (registre) :
    int capteur = 100;
    const volatile int *registre = &capteur;
    printf("\t*registre (const volatile) = %d\n", *registre);

 // static volatile sig_atomic_t : le gestionnaire sur_signal positionne le drapeau
    (void)signal(SIGINT, sur_signal);
    if (raise(SIGINT) == 0)
        printf("\tdrapeau_signal (static volatile) après raise(SIGINT) = %d\n", (int)drapeau_signal);
    drapeau_signal = 0;
    (void)signal(SIGINT, SIG_DFL); // rétablit le comportement par défaut
}

// restrict : promesse faite au compilateur : dst et src ne se recouvrent pas, il peut donc
// optimiser en vectorisant. Si les zones se recouvrent, le comportement est indéfini (voir pour cela memmove()).
// static inline : suggestion d'insérer le corps à l'endroit de l'appel (petite fonction appelée souvent).
static inline void copier_int(int *restrict dst, const int *restrict src, size_t n) {
    for (size_t i = 0; i < n; ++i)
        dst[i] = src[i];
}

static void section_4_arithmetique_pointeurs() {
    printf("\n@@@@ 4 - ARITHMÉTIQUE DES POINTEURS @@@@\n");
    int a[5] = {10, 20, 30, 40, 50};
    int *p = a; // équivaut à &a[0]

 // p[i] est défini comme *(p + i)
    printf("\t*p = %d, *(p + 2) = %d, p[3] = %d\n", *p, *(p + 2), p[3]);

 // p + 1 avance d'UN ÉLÉMENT (sizeof(int) octets) et non d'un octet
    printf("\t(char *)(p + 1) - (char *)p = %td octets (sizeof(int) = %zu)\n",
           (char *)(p + 1) - (char *)p, sizeof(int));

 // Un pointeur « fin » (un après le dernier élément) est autorisé, mais il ne faut pas le déréférencer.
    const int *end = a + 5;
    ptrdiff_t dist = end - p; // soustraction : nombre d'ÉLÉMENTS entre les deux
    printf("\tend - p = %td éléments\n", dist);

    int copie[5];
    copier_int(copie, a, 5); // deux zones distinctes : la promesse restrict est tenue
    printf("\tcopier_int (restrict) : copie[4] = %d\n", copie[4]);

    printf("\tParcours :");
    for (const int *q = a; q != end; ++q)
        printf(" %d", *q);
    printf("\n");
}

[[nodiscard]] static size_t taille_vue_par_la_fonction(const int *arr) { // ou const int arr[]
    return sizeof arr; // taille d'un pointeur, pas du tableau
}

static void section_5_tableau_vs_pointeur() {
    printf("\n@@@@ 5 - TABLEAU VS POINTEUR : SIZEOF ET DÉCROISSANCE @@@@\n");
    int a[5] = {1, 2, 3, 4, 5};
    int *p = a; // le tableau « décroit » en pointeur vers son 1er élément

    printf("\ta(int) = [");
    for (int i = 0; i < 5; i++) {
        printf("%d%s", a[i], (i < 4) ? ", " : "");
    }
    printf("]\n");
    printf("\tsizeof(a) = %zu (le tableau entier : %zu*%zu)\n", sizeof a, sizeof(a) / sizeof(a[0]), sizeof a[0]);
    printf("\tsizeof(p) = %zu (un pointeur)\n", sizeof p);
    printf("\tdans une fonction : sizeof = %zu\n", taille_vue_par_la_fonction(a));
    printf("\tnombre d'éléments = sizeof a / sizeof a[0] = %zu\n", sizeof a / sizeof a[0]);

 // &a est un pointeur vers le TABLEAU entier (type int (*)[5])
    int (*pa)[5] = &a;
    printf("\tsizeof(*pa) = %zu ; (*pa)[2] = %d\n", sizeof *pa, (*pa)[2]);

 // typeof() est standard ; b a le même type que a (int[5]), initialisé à zéro
    typeof(a) b = {};
    printf("\ttypeof(a) b = {} : sizeof(b) = %zu, b[4] = %d\n", sizeof b, b[4]);

 // alignof() : alignement requis du type (l'adresse d'un objet est un multiple de cette valeur).
 // max_align_t : le type le plus contraignant, malloc() renvoie une adresse alignée dessus.
    printf("\talignof(int) = %zu, alignof(double) = %zu, alignof(Point) = %zu, alignof(max_align_t) = %zu\n",
           alignof(int), alignof(double), alignof(Point), alignof(max_align_t));

 // alignas() : exige une adresse multiple de 32 (utile pour SIMD et cache).
    alignas(32) char tampon[64];
    printf("\ttampon (alignas(32)) : adresse %% 32 = %zu\n", (size_t)((uintptr_t)tampon % 32));

 // static_assert() : est vérifié lors de la compilation, aucune trace à l'exécution
    static_assert(sizeof a / sizeof a[0] == 5, "a doit contenir 5 éléments");
}

static void section_6_chaines() {
    printf("\n@@@@ 6 - CHAÎNES : char[] VS const char * @@@@\n");

    char modifiable[] = "abc"; // copie sur la pile : modifiable
    modifiable[0] = 'X';
    printf("\tchar[] : \"%s\", sizeof = %zu (3 lettres + '\\0')\n", modifiable, sizeof modifiable);

    const char *str = "abc"; // chaîne littérale : la modifier est un comportement indéfini
    printf("\tconst char * : \"%s\", sizeof = %zu (un pointeur), strlen = %zu\n", str, sizeof str, strlen(str));

 // Parcours d'une chaîne avec un pointeur, jusqu'au '\0'
    size_t n = 0;
    for (const char *c = str; *c != '\0'; ++c)
        ++n;
    printf("\tlongueur comptée avec un pointeur = %zu\n", n);
}

static void section_7_pointeur_structure() {
    printf("\n@@@@ 7 - STRUCTURE VS POINTEUR DE STRUCTURE @@@@\n");
    Point p = {7.0, 2.0};
    Point *pp = &p;

    printf("\tp.x\t= %.2f\n", p.x);
    printf("\tpp->x\t= %.2f\n", pp->x);
    printf("\t(*pp).x\t= %.2f\n", (*pp).x);

 // offsetof : décalage en octets d'un membre dans sa structure.
 // Adresse du membre y = adresse de la structure (en char *) + décalage.
    printf("\toffsetof(Point, y) = %zu octets\n", offsetof(Point, y));
    const double *py = (const double *)((const char *)pp + offsetof(Point, y));
    printf("\t*py (adresse calculée avec offsetof) = %.2f\n", *py);
}

// La structure Vector possède un pointeur vers des données
[[nodiscard("Don't forget owned_vector_free()")]] static Vector owned_vector_create(size_t n) {
    Vector v = { .data = nullptr, .n = 0 };
    if (n == 0)
        return v;
    v.data = calloc(n, sizeof(double));
    if (v.data)
        v.n = n;

    return v;
}

static void owned_vector_free(Vector *v) {
    if (v) {
        free(v->data);
        v->data = nullptr;
        v->n = 0;
    }
}

static void section_8_structure_avec_pointeur() {
    printf("\n@@@@ 8 - STRUCTURE CONTENANT UN POINTEUR @@@@\n");
    Vector v = owned_vector_create(3);
    if (v.data) {
        v.data[0] = 1.0;
        v.data[1] = 2.0;
        v.data[2] = 3.0;
        printf("\tv.data[1] = %.2f\n", v.data[1]);
    }
    owned_vector_free(&v);
}

// Retourne un pointeur vers un int alloué (l'appelant doit le libérer avec free)
[[nodiscard("Don't forget free()")]] static int *create_int(int value) {
    int *p = malloc(sizeof(int));
    if (p)
        *p = value;

    return p;
}

// Retourne un pointeur vers une structure allouée
[[nodiscard("Don't forget free()")]] static Point *create_point(double x, double y) {
    Point *p = malloc(sizeof(Point));
    if (p) {
        p->x = x;
        p->y = y;
    }

    return p;
}

// Retourne une structure par valeur (copie)
[[nodiscard]] static Point make_point(double x, double y) {
    Point p = {x, y};
    return p;
}

static void section_9_retour_de_fonction() {
    printf("\n@@@@ 9 - RETOUR DE POINTEUR VS RETOUR DE STRUCTURE @@@@\n");

    auto pi = create_int(2026); // C23 : auto déduit int *
    if (pi) {
        printf("\t*create_int(2026) = %d\n", *pi);
        free(pi);
    }

    auto pp1 = create_point(1.5, 2.5);   // Point *
    if (pp1) {
        printf("\tcreate_point(1.5, 2.5) = (%.2f, %.2f)\n", pp1->x, pp1->y);
        free(pp1);
    }

    auto pp2 = make_point(3.5, 4.5);   // Point
    printf("\tmake_point(3.5, 4.5) = (%.2f, %.2f)\n", pp2.x, pp2.y);
}

static void section_10_pointeurs_invalides() {
    printf("\n@@@@ 10 - POINTEURS INVALIDES ET PRÉVENTION @@@@\n");
    int *p = malloc(sizeof *p);
    if (!p)
        return;
    *p = 7;
    printf("\t*p = %d avant free\n", *p);

    free(p);
    p = nullptr; // reste ensuite sans danger

    printf("\taprès free + nullptr : p %s nullptr\n", p == nullptr ? "==" : "!=");

 // nullptr_t : contrairement à NULL (macro valant 0 ou (void *)0 selon l'implémentation),
 // a un type précis : il se convertit en pointeur ou en bool, mais en aucun autre type arithmétique.
    nullptr_t rien = nullptr;
    int *q = rien;
    char *r = rien;
    printf("\tnullptr_t -> int * : %s, -> char * : %s, sizeof(nullptr_t) = %zu\n",
           q == nullptr ? "nullptr" : "?", r == nullptr ? "nullptr" : "?", sizeof rien);
}

[[nodiscard]] static bool int_array_push(IntArray *a, int v) {
    if (a->size == a->cap) {
        size_t var = 4;
        size_t octets;
        if (a->cap && ckd_mul(&var, a->cap, 2))
            return false;
        if (ckd_mul(&octets, var, sizeof *a->data))
            return false;
        int *tmp = realloc(a->data, octets);
        if (!tmp)
            return false; // a->data est toujours valide et à libérer
        a->data = tmp; // l'adresse a pu changer : l'ancienne devient invalide
        a->cap = var;
    }
    a->data[a->size++] = v;
    return true;
}

static void section_11_realloc_sur() {
    printf("\n@@@@ 11 - REALLOC SÛR (TABLEAU QUI GRANDIT) @@@@\n");
    IntArray a = {};   // {} initialise tout à zéro
    for (int i = 0; i < 10; ++i)
        if (!int_array_push(&a, i * i))
            break;
    if (a.size > 0)
        printf("\tsize = %zu, cap = %zu, dernier = %d\n", a.size, a.cap, a.data[a.size - 1]);
    free(a.data);
}

// Node ** : on peut modifier le pointeur de tête lui-même (insertion en tête, suppression)
[[nodiscard]] static bool list_push_front(Node **head, int x) {
    Node *n = malloc(sizeof *n);
    if (!n)
        return false;
    n->value = x;
    n->next = *head;
    *head = n;
    return true;
}

// Suppression sans cas particulier pour la tête : pp pointe vers « le pointeur à modifier »
[[nodiscard]] static bool list_remove(Node **head, int x) {
    for (Node **pp = head; *pp; pp = &(*pp)->next) {
        if ((*pp)->value == x) {
            Node *dead = *pp;
            *pp = dead->next;
            free(dead);
            return true;
        }
    }

    return false;
}

static void list_free(Node **head) {
    while (*head) {
        Node *next = (*head)->next;
        free(*head);
        *head = next;
    }
}

static void list_print(const Node *head) {
    printf("\tliste :");
    for (const Node *n = head; n; n = n->next)
        printf(" %d", n->value);
    printf("\n");
}

static void section_12_liste_chainee() {
    printf("\n@@@@ 12 - LISTE CHAÎNÉE ET Node ** @@@@\n");
    Node *head = nullptr;
    for (int i = 3; i >= 1; --i)
        if (!list_push_front(&head, i))
            break;
    list_print(head);
    if (list_remove(&head, 2))
        list_print(head);
    if (list_remove(&head, 1))
        list_print(head);
    (void)list_remove(&head, 5); // résultat ignoré volontairement avec (void)
    list_free(&head);
    printf("\taprès list_free : head %s nullptr\n", head == nullptr ? "==" : "!=");
}

static void section_13_tableau_2d() {
    printf("\n@@@@ 13 - TABLEAU 2D ET POINTEURS @@@@\n");
    int arr[2][3] = {{1, 2, 3}, {4, 5, 6}};

 // Pointeur vers une ligne (tableau de 3 int)
    int (*p_row)[3] = arr;
    printf("\tarr[1][2] = %d\n", arr[1][2]);
    printf("\tp_row[1][2] = %d\n", p_row[1][2]);

 // Pointeur vers le tableau entier 2D
    int (*p_whole)[2][3] = &arr;
    printf("\t(*p_whole)[1][1] = %d\n", (*p_whole)[1][1]);

 // Tableau de pointeurs (différent de pointeur vers tableau !)
    int a = 10, b = 20, c = 30;
    int *array_of_ptrs[3] = {&a, &b, &c};
    printf("\t*array_of_ptrs[2] = %d\n", *array_of_ptrs[2]);
}

// Création d'une matrice dynamique (allocation ligne par ligne)
[[nodiscard("Don't forget MatrixDynamic_free()")]] static MatrixDynamic MatrixDynamic_create(size_t rows, size_t cols) {
    MatrixDynamic m = { .data = nullptr, .rows = rows, .cols = cols };
    if (rows == 0 || cols == 0)
        return m;

    m.data = calloc(rows, sizeof *m.data);
    if (!m.data) {
        m.rows = m.cols = 0;
        return m;
    }

    for (size_t i = 0; i < rows; i++) {
        m.data[i] = calloc(cols, sizeof(int));
        if (!m.data[i]) {
   // Nettoyage en cas d'échec partiel
            for (size_t j = 0; j < i; j++)
                free(m.data[j]);
            free(m.data);
            m.data = nullptr;
            m.rows = 0;
            m.cols = 0;
            return m;
        }
    }
    return m;
}

static void MatrixDynamic_free(MatrixDynamic *m) {
    if (!m || !m->data)
        return;
    for (size_t i = 0; i < m->rows; i++)
        free(m->data[i]);
    free(m->data);
    m->data = nullptr;
    m->rows = 0;
    m->cols = 0;
}

// Tableau 2D en paramètre : int m[2][3] est en réalité int (*m)[3].
// Seule la seconde dimension compte : le « 2 » est ignoré (sizeof m = taille d'un pointeur).
static void print_matrix_fixed(int m[2][3]) {
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 3; j++)
            printf("\tm[%d][%d] = %d\n", i, j, m[i][j]);
}

// Pointeur vers une ligne (int[3]) : équivalent, mais explicite sur le type
static void print_matrix_ptr(int (*m)[3], size_t rows) {
    for (size_t i = 0; i < rows; i++)
        for (int j = 0; j < 3; j++)
            printf("\tm[%zu][%d] = %d\n", i, j, m[i][j]);
}

// Pointeur de pointeur (matrice dynamique) : nécessite rows et cols
static void print_matrix_dynamic(int **m, size_t rows, size_t cols) {
    for (size_t i = 0; i < rows; i++)
        for (size_t j = 0; j < cols; j++)
            printf("\tm[%zu][%zu] = %d\n", i, j, m[i][j]);
}

// Structure contenant un tableau 2D, passée par pointeur
static void print_matrix_struct(const MatrixFixed *m) {
    for (size_t i = 0; i < m->rows; i++)
        for (size_t j = 0; j < m->cols; j++)
            printf("\tm->data[%zu][%zu] = %d\n", i, j, m->data[i][j]);
}

static void section_14_tableau_2d_argument() {
    printf("\n@@@@ 14 - TABLEAU 2D EN ARGUMENT @@@@\n");

    int arr[2][3] = {{1, 2, 3}, {4, 5, 6}};
    print_matrix_fixed(arr);
    print_matrix_ptr(arr, 2);

    MatrixDynamic d = MatrixDynamic_create(2, 3);
    if (d.data) {
        d.data[0][0] = 7;
        d.data[1][2] = 8;
        print_matrix_dynamic(d.data, d.rows, d.cols);
        MatrixDynamic_free(&d);
    }

    MatrixFixed f = { .data = {{9, 10, 11}, {12, 13, 14}}, .rows = 2, .cols = 3 };
    print_matrix_struct(&f);
}

// Retour d'une structure contenant un tableau 2D à taille fixe (copie)
[[nodiscard]] static MatrixFixed make_matrix_fixed() {
    MatrixFixed m = { .data = {{1, 0, 0}, {0, 1, 0}}, .rows = 2, .cols = 3 };

    return m;
}

// Retour d'une structure contenant un tableau de pointeurs (lignes) alloué dynamiquement
[[nodiscard("Don't forget MatrixDynamic_free()")]] static MatrixDynamic make_matrix_dynamic(size_t rows, size_t cols) {
    return MatrixDynamic_create(rows, cols);
}

// Retour d'un pointeur vers la première ligne d'un tableau 2D statique (DANGEREUX si local)
// Ici, le tableau est statique, donc valide après le retour.
[[nodiscard]] static int (*make_matrix_static())[3] {
    static int m[2][3] = {{1, 2, 3}, {4, 5, 6}};

    return m;
}

static void section_15_tableau_2d_retour() {
    printf("\n@@@@ 15 - TABLEAU 2D RETOURNÉ @@@@\n");

 // Copie de structure (safe)
    MatrixFixed f = make_matrix_fixed();
    printf("\tf.data[1][1] = %d\n", f.data[1][1]);

 // Pointeur vers données dynamiques
    MatrixDynamic d = make_matrix_dynamic(2, 3);
    if (d.data) {
        d.data[1][2] = 99;
        printf("\td.data[1][2] = %d\n", d.data[1][2]);
        MatrixDynamic_free(&d);
    }

 // Pointeur vers la première ligne du tableau statique
    int (*p)[3] = make_matrix_static();
    printf("\tp[1][2] = %d\n", p[1][2]);
}

static void section_16_tableau_2d_structure() {
    printf("\n@@@@ 16 - TABLEAU 2D DANS UNE STRUCTURE @@@@\n");

    MatrixFixed f = {
        .data = {{1, 2, 3}, {4, 5, 6}},
        .rows = 2, .cols = 3
    };
    printf("\tf.data[1][2] = %d\n", f.data[1][2]);

    MatrixDynamic d = MatrixDynamic_create(2, 3);
    if (d.data) {
        d.data[0][0] = 10;
        d.data[1][2] = 20;
        printf("\td.data[1][2] = %d\n", d.data[1][2]);
        MatrixDynamic_free(&d);
    }
}

static void section_17_triple_pointeur() {
    printf("\n@@@@ 17 - TRIPLE POINTEUR SUR UNE MATRICE DYNAMIQUE @@@@\n");

 // Matrice dynamique : int** (pointeur de pointeur)
    MatrixDynamic d = MatrixDynamic_create(2, 3);
    if (!d.data)
        return;

    d.data[0][1] = 2026;

 // Pointeur vers le pointeur de pointeur
    int ***ppp = &d.data;

 // Accès correct : *ppp est int**, donc (*ppp)[i][j] est valide
    printf("\t(*ppp)[0][1] = %d\n", (*ppp)[0][1]);

 // Modification via triple pointeur
    (*ppp)[1][2] = 77;
    printf("\td.data[1][2] = %d\n", d.data[1][2]);

    MatrixDynamic_free(&d);
}

static void section_18_structure_hybride() {
    printf("\n@@@@ 18 - STRUCTURE HYBRIDE (FIXE + DYNAMIQUE) @@@@\n");

    MatrixHybrid h = {
        .fixed = {{1, 2, 3}, {4, 5, 6}}, .dynamic = nullptr, .dyn_rows = 0, .dyn_cols = 0
    };

    MatrixDynamic d = MatrixDynamic_create(2, 2);
    if (d.data) {
        h.dynamic = d.data;
        h.dyn_rows = d.rows;
        h.dyn_cols = d.cols;
        h.dynamic[0][0] = 100;
    }

    printf("\th.fixed[1][2] = %d\n", h.fixed[1][2]);
    if (h.dynamic) // l'allocation a pu échouer : ne pas déréférencer nullptr
        printf("\th.dynamic[0][0] = %d\n", h.dynamic[0][0]);

 // Libération
    if (h.dynamic) {
        for (size_t i = 0; i < h.dyn_rows; i++)
            free(h.dynamic[i]);
        free(h.dynamic);
    }
}

// Déclaration : int ***liste
// liste pointe vers le premier élément d'un bloc alloué dynamiquement, dont chaque élément est de type int**.
// C'est la forme utilisée pour un tableau dynamique de matrices, où chaque matrice (int**) est
// elle-même un tableau de pointeurs vers ses lignes.

// Tolère les pointeurs nuls : utilisable aussi pour nettoyer une création partielle.

static void free_list_of_matrices(int ***liste, size_t n, size_t rows) {
    if (!liste)
        return;
    for (size_t k = 0; k < n; k++) {
        if (liste[k]) {
            for (size_t i = 0; i < rows; i++)
                free(liste[k][i]);
            free(liste[k]);
        }
    }
    free(liste);
}

// Crée un tableau de `n` matrices de `rows x cols`, chacune allouée dynamiquement. Retourne un pointeur vers le tableau (int***)
// ou nullptr en cas d'échec.
[[nodiscard("Don't forget free_list_of_matrices()")]] static int ***create_list_of_matrices(size_t n, size_t rows, size_t cols) {
    if (n == 0)
        return nullptr;
    int ***liste = calloc(n, sizeof *liste); // tous les liste[k] = nullptr
    if (!liste)
        return nullptr;

    for (size_t k = 0; k < n; k++) {
        MatrixDynamic m = MatrixDynamic_create(rows, cols);
        if (!m.data) { // échec (ou rows/cols == 0)
            free_list_of_matrices(liste, n, rows); // tolère les liste[k] nuls
            return nullptr;
        }
        liste[k] = m.data;
    }
    return liste;
}

static void section_19_tableau_de_matrices() {
    printf("\n@@@@ 19 - TABLEAU DYNAMIQUE DE MATRICES (int ***) @@@@\n");

    constexpr size_t n = 2;
    constexpr size_t rows = 2;
    constexpr size_t cols = 3;

 // liste est de type int*** : pointeur vers le premier élément d'un tableau de int**
    int ***liste = create_list_of_matrices(n, rows, cols);
    if (!liste) {
        printf("\tAllocation échouée\n");
        return;
    }

 // Remplissage : liste[k][i][j] = 10*k + i + j
    for (size_t k = 0; k < n; k++)
        for (size_t i = 0; i < rows; i++)
            for (size_t j = 0; j < cols; j++)
                liste[k][i][j] = (int)(10 * k + i + j);

 // Accès : liste[k] est un int**, liste[k][i] est un int*, liste[k][i][j] est un int
    printf("\tliste[0][1][2] = %d\n", liste[0][1][2]);
    printf("\tliste[1][0][1] = %d\n", liste[1][0][1]);

 // On peut aussi passer liste[k] à une fonction qui attend un int**
 // (par exemple print_matrix_dynamic de la section 14)
    printf("\tMatrice 1 :\n");
    print_matrix_dynamic(liste[1], rows, cols);

    free_list_of_matrices(liste, n, rows);
}

static void print_int(void *p) {
    printf("\tint : %d\n", *(int*)p);
}

static void print_double(void *p) {
    printf("\tdouble : %.2f\n", *(double*)p);
}

// _Generic : choix à la compilation selon le type de l'expression.
// Alternative typée à void* : le compilateur vérifie le type, pas de cast.
#define NOM_TYPE(x) _Generic((x), int: "int", double: "double", char *: "char *", default: "autre")
#define AFFICHER(x) _Generic((x), int: print_int, double: print_double)(&(x))

static void section_20_void_generique() {
    printf("\n@@@@ 20 - VOID* ET _Generic @@@@\n");
    int i = 2026;
    double d = 3.14;
    print_int(&i);
    print_double(&d);

 // Même résultat, mais la fonction est choisie par le compilateur d'après le type
    AFFICHER(i);
    AFFICHER(d);
    printf("\tNOM_TYPE(i) = %s, NOM_TYPE(d) = %s, NOM_TYPE(&i) = %s\n", NOM_TYPE(i), NOM_TYPE(d), NOM_TYPE(&i));
}

static void section_21_union() {
    printf("\n@@@@ 21 - POINTEUR VERS MEMBRE D'UNE UNION DANS UNE STRUCTURE @@@@\n");
    typedef struct {
        bool is_scalar;
        union {
            double s;
            double *v;
        } data;
    } Strunion;

    Strunion su = { .is_scalar = false, .data.v = (double[]){ 3.14, 2.71 } };
    double **ptr = &su.data.v;
    printf("\t(*ptr)[0] = %.2f\n", (*ptr)[0]);
    printf("\t(*ptr)[1] = %.2f\n", (*ptr)[1]);
}

typedef void (*Handler)(int);

static void handler_a(int x) {
    printf("\thandler_a(%d)\n", x);
}

static void handler_b(int x) {
    printf("\thandler_b(%d)\n", x);
}

// Fonction qui prend un pointeur de fonction en argument (callback)
static void execute(Handler h, int value) {
    if (h)
        h(value);
}

// Fonction qui retourne un pointeur de fonction
[[nodiscard]] static Handler get_handler(bool use_a) {
    return use_a ? handler_a : handler_b;
}

static void section_22_pointeur_de_fonction() {
    printf("\n@@@@ 22 - POINTEURS DE FONCTION : BASES @@@@\n");

    Handler h = handler_a;
    h(10);

 // Table de dispatch (remplace un switch)
    Handler table[2] = { handler_a, handler_b };
    table[1](20);

 // Callback
    execute(handler_b, 30);

 // Retour de pointeur de fonction
    Handler chosen = get_handler(true);
    chosen(40);
}

[[nodiscard]] static int add(int x, int y) { return x + y; }
[[nodiscard]] static int sub(int x, int y) { return x - y; }
typedef int (*Operation)(int, int);
[[nodiscard]] static int appliquer(Operation op, int a, int b) { return op(a, b); }

static void section_23_table_operations() {
    printf("\n@@@@ 23 - POINTEURS DE FONCTION : TABLE D'OPÉRATIONS @@@@\n");

    int (*op)(int, int) = add; // 'op' pointe sur add
    printf("add(3,7) : %d\n", op(3, 7));

    op = sub; // puis sur sub
    printf("sub(3,7) : %d\n", (*op)(3, 7));

    // autre manière
    const Operation ops[] = {add, sub};
    const char symboles[] = {'+', '-'};
    for (size_t i = 0; i < sizeof ops / sizeof ops[0]; i++)
        printf("3 %c 7 = %d\n", symboles[i], appliquer(ops[i], 3, 7));
}

// Déclaration : int *(*ptr)(int *, size_t, int)
// Lecture : ptr est un pointeur vers une fonction prenant un int*, une taille et une valeur, et retournant un int*.
// C'est la forme utilisée pour les callbacks qui retournent un pointeur, par exemple une fonction qui cherche un élément dans un tableau
// et retourne un pointeur vers cet élément.

static int value_or(const int *p, int ret) { return p ? *p : ret; }

[[nodiscard]] static int *find_in_array(int *arr, size_t n, int value) {
    for (size_t i = 0; i < n; i++)
        if (arr[i] == value)
            return &arr[i];
    return nullptr;
}

// Une autre fonction du même type : retourne le maximum du tableau.
// Le paramètre 'value' est ignoré : il n'existe que pour avoir la même signature que ArraySearch.
[[nodiscard]] static int *max_in_array(int *arr, size_t n, [[maybe_unused]] int value) {
    if (n == 0)
        return nullptr;
    int *max = &arr[0];
    for (size_t i = 1; i < n; i++)
        if (arr[i] > *max)
            max = &arr[i];
    return max;
}

// Type : pointeur de fonction prenant un int*, une taille et une valeur, et retournant un int*
typedef int *(*ArraySearch)(int *arr, size_t n, int value);

// Fonction qui prend un pointeur de fonction en argument (callback)
[[nodiscard]] static int *apply_search(int *arr, size_t n, int value, ArraySearch search) {
    return search(arr, n, value);
}

static void section_24_fonction_retournant_int_ptr() {
    printf("\n@@@@ 24 - POINTEUR DE FONCTION RETOURNANT UN int* @@@@\n");

    int vec[] = {5, 8, 3, 1, 9, 2};
    const size_t n = sizeof vec / sizeof vec[0];

    int *(*ptr)(int *, size_t, int) = find_in_array;     // pointeur de fonction
    ArraySearch array[] = {find_in_array, max_in_array}; // tableau de pointeurs de fonctions

    printf("\tptr(9)\t\t\t= %d\n", value_or(ptr(vec, n, 9), -1));
    printf("\tarray[1]()\t\t= %d (max)\n", value_or(array[1](vec, n, 0), -1));
    printf("\tapply_search(max)\t= %d\n", value_or(apply_search(vec, n, 0, max_in_array), -1));
}

// Signature : prend un pointeur vers un Vector, retourne un double
typedef double (*VectorOp)(Vector *v);

// Implémentations concrètes
[[nodiscard]] static double vector_sum(Vector *v) {
    double s = 0.0;
    for (size_t i = 0; i < v->n; i++)
        s += v->data[i];
    return s;
}

[[nodiscard]] static double vector_max(Vector *v) {
    if (v->n == 0)
        return NAN;
    double m = v->data[0];
    for (size_t i = 1; i < v->n; i++)
        if (v->data[i] > m)
            m = v->data[i];
    return m;
}

// Fonction qui prend un pointeur de fonction en argument
[[nodiscard]] static double apply_vector_op(Vector *v, VectorOp op) {
    return op(v);
}

static void section_25_fonction_et_vecteur() {
    printf("\n@@@@ 25 - POINTEUR DE FONCTION AVEC POINTEUR DE VECTEUR @@@@\n");

    Vector v = { .data = (double[]){1.5, 2.5, 3.5, 4.5}, .n = 4 };

 // Pointeur de fonction simple
    VectorOp op = vector_sum;
    printf("\top(&v) = %.2f\n", op(&v));

 // Table de pointeurs de fonctions
    VectorOp ops[2] = { vector_sum, vector_max };
    printf("\tops[0](&v) = %.2f (somme)\n", ops[0](&v));
    printf("\tops[1](&v) = %.2f (max)\n", ops[1](&v));

 // Passage en argument (callback)
    printf("\tapply_vector_op(&v, vector_max) = %.2f\n", apply_vector_op(&v, vector_max));

 // Pointeur de pointeur de fonction
    VectorOp *pop = &op;
    printf("\t(*pop)(&v) = %.2f\n", (*pop)(&v));
}

// Prend un pointeur vers une ligne de 3 colonnes,
// ainsi que le nombre de lignes et retourne un int
typedef int (*MatrixOp)(int (*m)[3], size_t rows);

[[nodiscard]] static int matrix_sum(int (*m)[3], size_t rows) {
    int s = 0;
    for (size_t i = 0; i < rows; i++)
        for (int j = 0; j < 3; j++)
            s += m[i][j];

    return s;
}

[[nodiscard]] static int matrix_max(int (*m)[3], size_t rows) {
    if (rows == 0)
        return INT_MIN;
    int mx = m[0][0];
    for (size_t i = 0; i < rows; i++)
        for (int j = 0; j < 3; j++)
            if (m[i][j] > mx)
                mx = m[i][j];
    return mx;
}

// Fonction qui prend un pointeur de fonction en argument
[[nodiscard]] static int apply_matrix_op(int (*m)[3], size_t rows, MatrixOp op) {
    return op(m, rows);
}

static void section_26_fonction_et_matrice() {
    printf("\n@@@@ 26 - POINTEUR DE FONCTION AVEC POINTEUR DE LIGNES @@@@\n");

    int arr[2][3] = {{1, 2, 3}, {4, 5, 6}};

 // Pointeur de fonction simple
    MatrixOp op = matrix_sum;
    printf("\top(arr, 2) = %d (somme)\n", op(arr, 2));

 // Table de pointeurs de fonctions
    MatrixOp ops[2] = { matrix_sum, matrix_max };
    printf("\tops[0](arr, 2) = %d (somme)\n", ops[0](arr, 2));
    printf("\tops[1](arr, 2) = %d (max)\n", ops[1](arr, 2));

 // Passage en argument (callback)
    printf("\tapply_matrix_op(arr, 2, matrix_max) = %d\n", apply_matrix_op(arr, 2, matrix_max));

 // Pointeur de pointeur de fonction
    MatrixOp *pop = &op;
    printf("\t(*pop)(arr, 2) = %d\n", (*pop)(arr, 2));
}

// Chaque fonction retourne un pointeur vers une variable statique.
// Ces valeurs sont des constantes : le pointeur retourné est donc un const double *.
[[nodiscard]] static const double *get_pi() {
    static const double v = 3.141592;
    return &v;
}

[[nodiscard]] static const double *get_e() {
    static const double v = 2.718281;
    return &v;
}

[[nodiscard]] static const double *get_sqrt2() {
    static const double v = 1.414213;
    return &v;
}

// Un getter qui retourne un pointeur MODIFIABLE (compteur statique)
[[nodiscard]] static double *get_counter() {
    static double v = 0.0;
    
    return &v;
}

// Types : pointeur de fonction sans paramètre
typedef const double *(*ConstGetter)(); // retourne un pointeur vers un double constant
typedef double *(*MutableGetter)();  // retourne un pointeur vers un double modifiable

static void section_27_fonctions_retournant_variables() {
    printf("\n@@@@ 27 - TABLEAU DE POINTEURS DE FONCTIONS RETOURNANT DES POINTEURS DE VARIABLES @@@@\n");

 // Tableau de pointeurs de fonctions
    ConstGetter getters[3] = { get_pi, get_e, get_sqrt2 };
    const char *names[3] = { "pi", "e", "sqrt(2)" };

 // Appel via le tableau
    for (int i = 0; i < 3; i++) {
        auto p = getters[i](); // const double *
        printf("\t%s = %.5f (adresse %p)\n", names[i], *p, (const void *)p);
    }

 // Pointeur retourné MODIFIABLE : la variable statique est persistante entre les appels
    MutableGetter counter = get_counter;
    *counter() += 1.0;
    *counter() += 1.0;
    printf("\tcompteur = %.2f\n", *counter());

 // Pointeur vers le premier élément du tableau de pointeurs de fonctions
    ConstGetter *table_ptr = getters;
    printf("\t(*table_ptr[1])() = %.5f\n", *(*table_ptr[1])());
}

// Chaque fonction retourne un pointeur vers une structure Point statique
// (valide après le retour et partagée entre les appels)
[[nodiscard]] static Point *make_origin() {
    static Point p = {0.0, 0.0};
    return &p;
}

[[nodiscard]] static Point *make_unit_x() {
    static Point p = {1.0, 0.0};
    return &p;
}

[[nodiscard]] static Point *make_unit_y() {
    static Point p = {0.0, 1.0};
    return &p;
}

// Type : pointeur de fonction sans paramètre, retournant Point*
typedef Point *(*PointFactory)();

static void section_28_fonctions_retournant_structures() {
    printf("\n@@@@ 28 - TABLEAU DE POINTEURS DE FONCTIONS RETOURNANT DES POINTEURS DE STRUCTURES @@@@\n");

 // Tableau de pointeurs de fonctions
    PointFactory pntfact[3] = { make_origin, make_unit_x, make_unit_y };
    const char *names[3] = { "origin", "unit_x", "unit_y" };

 // Appel via le tableau
    for (int i = 0; i < 3; i++) {
        Point *p = pntfact[i]();
        printf("\t%s = (%.2f, %.2f) (adresse %p)\n", names[i], p->x, p->y, (void*)p);
    }

 // Modification via le pointeur retourné
    Point *p = pntfact[0]();
    p->x = 2026.0;
    p->y = 2027.0;
    printf("\tAprès modification : origine = (%.2f, %.2f)\n", p->x, p->y);

 // Pointeur de pointeur de fonction
    PointFactory *table_ptr = pntfact;
    Point *q = (*table_ptr[1])();
    printf("\t(*table_ptr[1])() = (%.2f, %.2f)\n", q->x, q->y);
}

// Tableau de 2 pointeurs vers des fonctions retournant un pointeur vers un double.
[[nodiscard]] static double *func_a() {
    static double v = 1.0;
    
    return &v;
}

[[nodiscard]] static double *func_b() {
    static double v = 2.0;

    return &v;
}

static void section_29_declaration_complexe() {
    printf("\n@@@@ 29 - LIRE UNE DÉCLARATION COMPLEXE @@@@\n");

 // Déclaration : tableau de 2 pointeurs vers des fonctions retournant un double*.
    double *(*table[2])() = { func_a, func_b };

    double *r0 = table[0]();
    double *r1 = table[1]();
    printf("\t*table[0]() = %.2f\n", *r0);
    printf("\t*table[1]() = %.2f\n", *r1);
}

// Déclaration : int* (*(*ptr[2])(int*))[3]
// Lecture (de l'identifiant vers l'extérieur) :
//   ptr          -> tableau de 2
//   (*ptr[2])    -> de pointeurs
//   (int*)       -> vers des fonctions prenant un int*
//   (*...)[3]    -> retournant un pointeur vers un tableau de 3
//   int*         -> éléments de type int*
//
// ptr est un tableau de 2 pointeurs vers des fonctions prenant un int* en argument
// et retournent un pointeur vers un tableau de 3 éléments de type int*.

// Une fonction qui retourne un pointeur vers un tableau statique de 3 int*.
// Le tableau est statique, donc valide après le retour.
[[nodiscard]] static int *(*get_array_of_ptrs(int *seed))[3] {
    static int *arr[3];
    static int values[3];
    for (int i = 0; i < 3; i++) {
        values[i] = *seed + i;
        arr[i] = &values[i];
    }
    return &arr;
}

// Une autre fonction du même type : retourne un pointeur vers un tableau
// de 3 int* où chaque élément pointe vers le double de la valeur d'entrée.
[[nodiscard]] static int *(*get_doubled_array(int *seed))[3] {
    static int *arr[3];
    static int values[3];
    for (int i = 0; i < 3; i++) {
        values[i] = (*seed + i) * 2;
        arr[i] = &values[i];
    }
    return &arr;
}

typedef int *(*(*ArrayFactory)(int *seed))[3];

static void section_30_fonctions_retournant_tableau() {
    printf("\n@@@@ 30 - FONCTIONS PRENANT UN int * ET RETOURNANT UN POINTEUR VERS UN TABLEAU DE 3 int * @@@@\n");

 // ptr est un tableau de 2 pointeurs vers des fonctions du type ArrayFactory
    ArrayFactory ptr[2] = { get_array_of_ptrs, get_doubled_array };

    int seed = 10;

 // Appel via le tableau : ptr[0] est un pointeur de fonction
    int *(*result0)[3] = ptr[0](&seed);
    printf("\tptr[0](&seed) : ");
    for (int i = 0; i < 3; i++)
        printf("%d ", *(*result0)[i]);
    printf("\n");

 // Appel de la seconde fonction
    int *(*result1)[3] = ptr[1](&seed);
    printf("\tptr[1](&seed) : ");
    for (int i = 0; i < 3; i++)
        printf("%d ", *(*result1)[i]);
    printf("\n");

 // Pointeur vers le tableau de pointeurs de fonctions
    ArrayFactory (*ptr_to_table)[2] = &ptr;
    int *(*result2)[3] = (*ptr_to_table)[0](&seed);
    printf("\t(*ptr_to_table)[0](&seed) : ");
    for (int i = 0; i < 3; i++)
        printf("%d ", *(*result2)[i]);
    printf("\n");
}

int main() {
    printf("\n-------------------------------------------------\n");
    printf("----> POINTEURS EN C : 30 EXEMPLES CONCRETS <----\n");
    printf("-------------------------------------------------\n");

    section_1_variable_et_passage();
    section_2_pointeurs_multiples();
    section_3_const();
    section_4_arithmetique_pointeurs();
    section_5_tableau_vs_pointeur();
    section_6_chaines();
    section_7_pointeur_structure();
    section_8_structure_avec_pointeur();
    section_9_retour_de_fonction();
    section_10_pointeurs_invalides();
    section_11_realloc_sur();
    section_12_liste_chainee();
    section_13_tableau_2d();
    section_14_tableau_2d_argument();
    section_15_tableau_2d_retour();
    section_16_tableau_2d_structure();
    section_17_triple_pointeur();
    section_18_structure_hybride();
    section_19_tableau_de_matrices();
    section_20_void_generique();
    section_21_union();
    section_22_pointeur_de_fonction();
    section_23_table_operations();
    section_24_fonction_retournant_int_ptr();
    section_25_fonction_et_vecteur();
    section_26_fonction_et_matrice();
    section_27_fonctions_retournant_variables();
    section_28_fonctions_retournant_structures();
    section_29_declaration_complexe();
    section_30_fonctions_retournant_tableau();
    printf("\n--- FIN ---\n");

    return EXIT_SUCCESS;
}