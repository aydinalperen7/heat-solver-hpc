
/* petsc.h will have everything we need */
#include <petsc.h>

//#include <vector>
/* Helper function to construct matrix */
int FormMatrix1D_4th(PetscInt n, PetscReal h, Mat* A)
{
  PetscInt ierr;
  ierr = MatSetValue( *A, 0, 0, 1.0, INSERT_VALUES );CHKERRQ(ierr);
  ierr = MatSetValue( *A, n-1, n-1, 1.0, INSERT_VALUES );CHKERRQ(ierr);

  for( PetscInt i = 1; i < n-1; i++ )
    {
      /* Central difference approximation for -u'':
         ( -u(x-h) + 2*u(x) - u(x+h) )/h^2 */
      PetscReal kii = -30.0;
      PetscReal kim1 = 16.0;
      PetscReal kim2 = -1.0;
      PetscReal kip1 = 16.0;
      PetscReal kip2 = -1.0;
      
      if (i == 1){
      ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i+2, kip2, INSERT_VALUES );CHKERRQ(ierr);
      }
      else if (i == n-2 ) {
      ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i-2, kim2, INSERT_VALUES );CHKERRQ(ierr);
      
      }
      else {

      ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i-2, kim2, INSERT_VALUES );CHKERRQ(ierr);
      ierr = MatSetValue( *A, i, i+2, kip2, INSERT_VALUES );CHKERRQ(ierr);
      
      
      }
      /* MatSetValues would be more efficient. */
      //ierr = MatSetValue( *A, i, i, kii, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i-1, kim1, INSERT_VALUES );CHKERRQ(ierr);
      //ierr = MatSetValue( *A, i, i+1, kip1, INSERT_VALUES );CHKERRQ(ierr);
    }
  
  return 0;
}

/* Helper function to construct right-hand-side */
int FormRhs1D_4th(PetscReal dx,PetscInt n, PetscReal t, PetscReal k, PetscScalar q_values,  Vec* b)
{
  PetscInt ierr;
  ierr = VecSetValue( *b, 0, t, INSERT_VALUES );CHKERRQ(ierr);
  ierr = VecSetValue( *b, n-1, t, INSERT_VALUES );CHKERRQ(ierr);
  //ierr = VecSetValue( *b, n-2, t, INSERT_VALUES );CHKERRQ(ierr);
  for( PetscInt i = 1; i < n-1; i++ )
    {
      PetscReal f = -q_values*dx*dx*12/k;

      ierr = VecSetValue( *b, i, f, INSERT_VALUES );CHKERRQ(ierr);
      if (i == 1 || i == n-2){
      ierr = VecSetValue( *b, i, f+t, INSERT_VALUES );CHKERRQ(ierr);
      }   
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
  PetscInt       nnz, n = 10;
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
  ierr = PetscOptionsGetInt(NULL,NULL,"-n",&n,NULL); CHKERRQ(ierr);
  printf("n = %i\n",n);

  dx = 1.0/(n-1);       /* mesh width */
  nnz = 5; /* # of nonzeros per row in the matrix */
  q_values  = 1.0;
  t  = 1.0;
  k = 1.0;
  /* create stiffness matrix */
  ierr = MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,nnz,NULL,&A);CHKERRQ(ierr);

  /* forms the element stiffness for the Laplacian */
  ierr = FormMatrix1D_4th(n,dx,&A);CHKERRQ(ierr);

  ierr = MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);
  ierr = MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY);CHKERRQ(ierr);

  /* create right hand side and solution */
  ierr = VecCreateSeq(PETSC_COMM_SELF,n,&x);CHKERRQ(ierr); 
  ierr = VecDuplicate(x,&b);CHKERRQ(ierr);

  ierr = VecSet(x,0.0);CHKERRQ(ierr);
  ierr = VecSet(b,0.0);CHKERRQ(ierr);

  //ierr = FormRhs(n,&b); CHKERRQ(ierr); 
  ierr = FormRhs1D_4th(dx,n,t,k,q_values,&b); CHKERRQ(ierr);
  ierr = VecAssemblyBegin(b);CHKERRQ(ierr);
  ierr = VecAssemblyEnd(b);CHKERRQ(ierr);
  
  //displayVector(b, "b");
  //displayMatrix(A, "A");

  /* solve linear system */
  ierr = KSPCreate(PETSC_COMM_WORLD,&ksp);CHKERRQ(ierr);
  ierr = KSPSetOperators(ksp,A,A);CHKERRQ(ierr);
  ierr = KSPSetTolerances(ksp, 1e-12, PETSC_DEFAULT, PETSC_DEFAULT, PETSC_DEFAULT);CHKERRQ(ierr);
  ierr = KSPSetType(ksp, KSPGMRES);
  ierr = KSPSetFromOptions(ksp);CHKERRQ(ierr);
  PetscLogDouble startTime, endTime;
  PetscTime(&startTime);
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
