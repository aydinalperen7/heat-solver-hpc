
/* petsc.h will have everything we need */
#include <petsc.h>

//#include <vector>
/* Helper function to construct matrix */
int FormMatrix_2D_4th(PetscInt n, PetscReal h, Mat* A)
{
  PetscInt ierr;
  //ierr = MatSetValue( *A, 0, 0, 1.0, INSERT_VALUES );CHKERRQ(ierr);
  //ierr = MatSetValue( *A, n-1, n-1, 1.0, INSERT_VALUES );CHKERRQ(ierr);


    PetscReal kii = -60.0;
    PetscReal kim1 = 16.0;
    PetscReal kim2 = -1.0;
    PetscReal kip1 = 16.0;
    PetscReal kip2 = -1.0;

    PetscReal kjm1 = 16.0;
    PetscReal kjm2 = -1.0;
    PetscReal kjp1 = 16.0;
    PetscReal kjp2 = -1.0; 
  for( PetscInt xx = 0; xx < n*n; xx++ )
    {
        int j = xx / n;
        int i = xx - j*n;
        int loc0 = (j) * n + (i-2);
        int loc1 = (j) * n + (i-1);
	    int loc2 = (j) * n + (i);
        int loc3 = (j) * n + (i+1);
        int loc4 = (j) * n + (i+2);
        int loc5 = (j-2) * n + (i);
	    int loc6 = (j-1) * n + (i);
        int loc7 = (j+1) * n + (i);
        int loc8 = (j+2) * n + (i);

      if (i == 0 || i == n - 1 || j == 0 || j == n - 1){
      ierr = MatSetValue( *A, loc2, loc2, 1.0, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i+2, kip2, INSERT_VALUES );CHKERRQ(ierr);
      }
      else if (i != 1 && i != n - 2 && j != 1 && j != n - 2) {
     ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
      ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

      ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr); 
      }
      else if (i == 1 || i == n - 2 || j == 1 || j == n - 2) {

            if (i == 1 && j==1){
                //ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                //ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);

            }

            else if (i == 1 && j == n-2) {

                //ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }

            else if (i == n-2 && j == n-2) {

                ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }

            else if (i == n-2 && j == 1) {

                ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                //ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }

            else if (i == 1) {

                //ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }

            else if (i == n-2) {

                ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }

            else if (j == 1) {

                ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                //ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }  

            else if (j == n-2) {

                ierr = MatSetValue( *A, loc2, loc0, kim2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc1, kim1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc2, kii, INSERT_VALUES );CHKERRQ(ierr); 
                ierr = MatSetValue( *A, loc2, loc3, kip1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc4, kip2, INSERT_VALUES );CHKERRQ(ierr);

                ierr = MatSetValue( *A, loc2, loc5, kjm2, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc6, kjm1, INSERT_VALUES );CHKERRQ(ierr);
                ierr = MatSetValue( *A, loc2, loc7, kjp1, INSERT_VALUES );CHKERRQ(ierr);
                //ierr = MatSetValue( *A, loc2, loc8, kjp2, INSERT_VALUES );CHKERRQ(ierr);



            }    

        }





      
      /* MatSetValues would be more efficient. */
      //ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
    }

  return 0;
}

/* Helper function to construct right-hand-side */
int FormRhs_2D_4th(PetscReal dx,PetscInt n, PetscReal t, PetscReal k, PetscScalar q_values,  Vec* b)
{
  PetscInt ierr;
  //ierr = VecSetValue( *b, n-2, t, INSERT_VALUES );CHKERRQ(ierr);


  //ierr = MatSetValue( *A, 0, 0, 1.0, INSERT_VALUES );CHKERRQ(ierr);
  //ierr = MatSetValue( *A, n-1, n-1, 1.0, INSERT_VALUES );CHKERRQ(ierr);


  for( PetscInt xx = 0; xx < n*n; xx++ )
    {
        int j = xx / n;
        int i = xx - j*n;
        int loc0 = (j) * n + (i-2);
        int loc1 = (j) * n + (i-1);
	int loc2 = (j) * n + (i);
        int loc3 = (j) * n + (i+1);
        int loc4 = (j) * n + (i+2);
        int loc5 = (j-2) * n + (i);
	int loc6 = (j-1) * n + (i);
        int loc7 = (j+1) * n + (i);
        int loc8 = (j+2) * n + (i);
        PetscReal f = (-q_values*dx*dx*12)/k;


      if (i == 0 || i == n - 1 || j == 0 || j == n - 1){
      ierr = VecSetValue( *b, loc2, t, INSERT_VALUES );CHKERRQ(ierr);
      }
      else if (i != 1 && i != n - 2 && j != 1 && j != n - 2) {
      ierr = VecSetValue( *b, loc2, f, INSERT_VALUES );CHKERRQ(ierr);

      }
      else if (i == 1 || i == n - 2 || j == 1 || j == n - 2) {

            if (i == 1 && j==1){
                ierr = VecSetValue( *b, loc2, f+2*t, INSERT_VALUES );CHKERRQ(ierr);

 

            }

            else if (i == 1 && j == n-2) {

                ierr = VecSetValue( *b, loc2, f+2*t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (i == n-2 && j == n-2) {

                ierr = VecSetValue( *b, loc2, f+2*t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (i == n-2 && j == 1) {

                ierr = VecSetValue( *b, loc2, f+2*t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (i == 1) {

                ierr = VecSetValue( *b, loc2, f+t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (i == n-2) {

                ierr = VecSetValue( *b, loc2, f+t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (j == 1) {

                ierr = VecSetValue( *b, loc2, f+t, INSERT_VALUES );CHKERRQ(ierr);




            }

            else if (j == n-2) {

                ierr = VecSetValue( *b, loc2, f+t, INSERT_VALUES );CHKERRQ(ierr);




            }

        }






      /* MatSetValues would be more efficient. */
      //ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
    }

  return 0;

 }
/* Helper function to output solution */
int OutputSolution( PetscInt n, Vec* x )
{
  PetscViewer viewer;

  PetscViewerASCIIOpen(PETSC_COMM_WORLD,"x.dat",&viewer);
  VecView(*x,viewer);
  PetscViewerDestroy(&viewer);

  return 0;
}

// Function to display vector contents
void displayVector(Vec vec, const char* name) {
    PetscPrintf(PETSC_COMM_WORLD, "Vector %s:\n", name);
    VecView(vec, PETSC_VIEWER_STDOUT_WORLD);
}

// Function to display matrix contents
void displayMatrix(Mat mat, const char* name) {
    PetscPrintf(PETSC_COMM_WORLD, "Matrix %s:\n", name);
    MatView(mat, PETSC_VIEWER_STDOUT_WORLD);
}

/* Main program */
int main(int argc,char **args)
{
  //Mat            A; 
  //PetscErrorCode ierr;
  //PetscInt       nnz, n = 10;
  //PetscReal      h;
  //Vec            x,b;
  //KSP            ksp;

  Mat            A;
  PetscErrorCode ierr;
  PetscInt       nnz, n = 100;
  PetscReal      dx,t,k;
  Vec            x,b;
  KSP            ksp;
  //PetscScalar    q_values[n];
  PetscReal      q_values;

  /* Only call this *once* in a program */
  PetscInitialize(&argc,&args,NULL,NULL);
  
  
  
 
  //PetscScalar q_values[n]; // Assuming PetscScalar for q_values

    // Initialize q_values with ones
  //for (PetscInt i = 0; i < n; i++) {
     //   q_values[i] = 1.0;
   // }
  /* get problem size */
  dx = 1.0/(n-1);
  //PetscInt n = N * N;
	
  ierr = PetscOptionsGetInt(NULL,NULL,"-n",&n,NULL); CHKERRQ(ierr);
  printf("n = %i\n",n);

  //dx = 1.0/(n-1);       /* mesh width */
  nnz = 9; /* # of nonzeros per row in the matrix */
  q_values  = 1.0;
  t  = 1.0;
  k = 1.0;
  /* create stiffness matrix */
  ierr = MatCreateSeqAIJ(PETSC_COMM_SELF,n*n,n*n,nnz,NULL,&A);CHKERRQ(ierr);

  /* forms the element stiffness for the Laplacian */
  ierr = FormMatrix_2D_4th(n,dx,&A);CHKERRQ(ierr);

  ierr = MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
  ierr = MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

  /* create right hand side and solution */
  ierr = VecCreateSeq(PETSC_COMM_SELF,n*n,&x);CHKERRQ(ierr); 
  ierr = VecDuplicate(x,&b);CHKERRQ(ierr);

  ierr = VecSet(x,0.0);CHKERRQ(ierr);
  ierr = VecSet(b,0.0);CHKERRQ(ierr);

  //ierr = FormRhs(n,&b); CHKERRQ(ierr); 
  ierr = FormRhs_2D_4th(dx,n,t,k,q_values,&b); CHKERRQ(ierr);
  ierr = VecAssemblyBegin(b);CHKERRQ(ierr);
  ierr = VecAssemblyEnd(b);CHKERRQ(ierr);
  
  //displayVector(b, "b");
  //displayMatrix(A, "A");
  PetscLogDouble startTime, endTime;
  PetscTime(&startTime);
  /* solve linear system */
  ierr = KSPCreate(PETSC_COMM_WORLD,&ksp);CHKERRQ(ierr);
  ierr = KSPSetOperators(ksp,A,A);CHKERRQ(ierr);
  ierr = KSPSetType(ksp, KSPGMRES);
  ierr = KSPSetTolerances(ksp, 1e-12, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);CHKERRQ(ierr);
  ierr = KSPSetFromOptions(ksp);CHKERRQ(ierr);
  ierr = KSPSolve(ksp,b,x);CHKERRQ(ierr);

  PetscTime(&endTime);
	
  PetscErrorCode reason;
  PetscInt nits;
  PetscReal rnorm;

  KSPGetConvergedReason(ksp, &reason);
  KSPGetIterationNumber(ksp, &nits);
  KSPGetResidualNorm(ksp, &rnorm);
  if(reason > 0)
    printf("Converged after %i iterations with a norm of the residual residual equal to %g\n", nits, rnorm);
  else
    printf("Did not converge after %i iterations\n", nits);
  
  printf("Solver runtime: %f seconds\n", (double)(endTime - startTime));

  /* output solution */
  ierr = OutputSolution(n,&x);CHKERRQ(ierr);

  /* Clean up */
  ierr = KSPDestroy(&ksp);CHKERRQ(ierr);
  ierr = VecDestroy(&x);CHKERRQ(ierr);
  ierr = VecDestroy(&b);CHKERRQ(ierr);
  ierr = MatDestroy(&A);CHKERRQ(ierr);

  /* Only call this *once* in a program */
  ierr = PetscFinalize();

  return 0;
}
