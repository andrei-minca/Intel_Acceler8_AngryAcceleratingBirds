// Andrei Minca & Bogdan Ivascu
// [Team - Angry Accelerating Birds]
//
#include <sys/types.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include <omp.h>
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// structures
typedef struct MSP
{
	int	x0, x1;
	int	y0, y1;
	int sum;
	MSP()
	{
		x0 = y0 = x1 = y1 = 0;
		sum	= 1<<31;
	}
}MSPStructType;
typedef struct workerStruct
{
	MSPStructType	_MSP;
	int *			_vKadane;
	int				_vlen;
	workerStruct()
	{
		_vKadane	= NULL;
		_vlen		= 0;
	}
	void setVKadane(int n)
	{
		if (n<1)	return;
		_vKadane	= new int[n]; memset(_vKadane,0,sizeof(int)*n);
		_vlen		= n;
	}
	~workerStruct()
	{
		if (_vKadane)	delete _vKadane;
	}
}workerSType;
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// debug functions
void printVector(int* vect, int n)
{
	int	i = 0;
	for (i = 0; i < n; i++)
		printf("%d ",vect[i]);
	printf("\n");
}
void printMatrix(int** matr, int nR, int nC)
{
	int	iR	= 0;
	int iC = 0;
	for (iR = 0 ; iR < nR; iR++)
	{
		for (iC = 0; iC < nC; iC++)
			printf("%d ",matr[iR][iC]);
		printf("\n");
	}
}
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// needed functions
int getFileContent (char * fileName, char * & pStrFC)
{	
	struct stat 	fstatS;
	// check file size
	if (stat(fileName,&fstatS))	return 1;
	//~~
	// alloc space for string
	pStrFC = new char[fstatS.st_size+1];
	memset(pStrFC,0,(fstatS.st_size+1)*sizeof(char));
	//~~
	FILE * fdS	= 0;
	// open file
	fdS = fopen(fileName,"r");
	if (fread(pStrFC,1,fstatS.st_size,fdS)<1) {fclose(fdS);delete pStrFC;return 2;};
	//~~
	// close file
	fclose(fdS);
	//~~
	// everything ok
	return 0;
}
int getMatrixAsVectorFromString(/*InParallel(int nW,*/ char * pStrFC, int* & vMatr, int & vLen)
{
	int				nR		= 0;
	int				len		= 0;
	int				i		= 0;
	int				countV;
	int *			pV;
	//~~
	len = (int)strlen(pStrFC);
	//~~
	// counter
	countV 	= 0;
	// alloc space for length of file divided by 2 + 1, as smallest number format is "N "
	//	in auxiliar vector
	pV		= new int[len/2+1];
	memset(pV,0,sizeof(int)*(len/2+1));
	// iterate through string
	// for large files this can be parralized
	//	[we tried this but we got problems with atoi or sscanf functions]
	// !!!string's file must have a new line at the end and just one!!!
	for (i = 0; i < len; i++)
	{
		// new line
		if (pStrFC[i] == 10)
		{
			//#pragma omp critical
			nR++;
			continue;
		}
		// middle number
		if (i && (pStrFC[i-1]!=32 && pStrFC[i-1]!=10)) continue;
		// space
		if (pStrFC[i] == 32) continue;
		// number
		if (i && (pStrFC[i-1]==32||pStrFC[i-1]==10))
		{
			pV[countV++] = atoi(pStrFC+i);
		}
		// first number
		if (!i)
		{
			pV[countV++] = atoi(pStrFC+i);
		}
	}
	// copy from aux vector in main vector
	vLen = countV;
	vMatr = new int[vLen];
	memcpy(vMatr,pV,sizeof(int)*countV);
	// free space
	if (pV)		delete pV;
	//~~
	// return number of rows
	return nR;
}

int computeKadaneForVector(int * vVect, int len, MSPStructType & mspSolution)
{
	int t	= 0;
	int i,j	= 0;

	mspSolution.x0	= 0;
	mspSolution.x1	= 0;
	mspSolution.sum	= 1<<31;

	for( i = 0; i < len; i++)
	{
		t = t + vVect[i];
		if(t > mspSolution.sum)
		{
			mspSolution.x0	= j;
			mspSolution.x1	= i;
			mspSolution.sum	= t;
		}
		if(t<0)
		{
			t = 0;
			j = i + 1;
		}
	}
	return 0;
}
int computeMSPInParallel(int nW, int** matr, int nRows, int nCols, MSPStructType & mspSolution)
{
	int		nTasks, nMin, nMax;
	int		bRC;
	int		i = 0, iMax, iW, iT, iR, iC;
	// nRows ? nCols, which is bigger
	//--
	bRC	= nRows >= nCols ? 1 : 0;
	//--
	nMax	= nRows * bRC + nCols * !bRC;
	nMin	= nRows * !bRC + nCols * bRC;
	// number of possible tasks in parralel
	// !!!very scalable!!!
	nTasks	= nMax*(nMax+1)/2;
	//--
	// kadane tasks
	//	[the matrix is parsed with these tasks to apply a 1-D Kadane algorithm]
	int* KTV_IndexFrom = NULL;	// index from for task
	int* KTV_RCInSpawn = NULL;	// how much to spwan from index
	KTV_IndexFrom	= new int[nTasks]; memset(KTV_IndexFrom,0,sizeof(int)*nTasks);
	KTV_RCInSpawn	= new int[nTasks]; memset(KTV_RCInSpawn,0,sizeof(int)*nTasks);
	// build kadane task vectors ( size = nMax(nMax+1)/2 ) :
	//	[also in parallel]
	int iTs, iTe = 0;
	#pragma omp parallel for private(iMax,iT,iTs,iTe)
	//	do iMax -> [1 .. nMax]
	for (iMax = 1; iMax <= nMax; iMax++)
	{
		// do iT -> [(nMax-iMax)*iMax + iMax(iMax+1)/2 - (nMax-iMax) .. (nMax-iMax)*iMax + iMax(iMax+1)/2];
		iTs	= (nMax-iMax)*(iMax-1) + iMax*(iMax+1)/2 - 1;
		iTe	= (nMax-iMax)*iMax + iMax*(iMax+1)/2;
		for (iT = iTs; iT < iTe; iT++)
		{
			// - index vector			: KTV_IndexFrom[iT] = iT-iTs;
			KTV_IndexFrom[iT] = iT-iTs;
			// - R or C interval vector	: KTV_RCInSpawn[iT] = iMax;
			KTV_RCInSpawn[iT] = iMax;
		}
	}
	// do kadane tasks
	//	prepare workers
	workerSType * vWS	= new workerSType[nW];
	for (iW = 0; iW < nW; iW++)	{vWS[iW].setVKadane(nMin);}
	// do tasks
	//	O( nMax*(nMax+1)/2 * nMin ) and there can be nMax*(nMax+1)/2 independent tasks
	if (bRC)
	{// nRows > nCols
		//~~
		// compute prefixes on columns
		//	[in parallel]
		#pragma omp parallel for private(iR)
		for (iC=0; iC<nCols; iC++) for (iR=1; iR<nRows; iR++) matr[iR][iC] += matr[iR-1][iC];
		// compute kadane tasks
		//	[in parallel]
		int iMin,iMax0,iMax1;
		#pragma omp parallel for private(iMin,iMax0,iMax1)
		for (iT = 0; iT < nTasks; iT++)
		{
			int	tid	= omp_get_thread_num();
			// fill worker vector from task for Kadane 1-D algorithm
			iMax0 = KTV_IndexFrom[iT];
			iMax1 = KTV_IndexFrom[iT] + KTV_RCInSpawn[iT]-1;
			if (iMax0)
				for (iMin = 0; iMin < nMin; iMin++)
					vWS[tid]._vKadane[iMin] = matr[iMax1][iMin] - matr[iMax0-1][iMin];
			else
				for (iMin = 0; iMin < nMin; iMin++)
					vWS[tid]._vKadane[iMin] = matr[iMax1][iMin];
			// compute Kadane 1-D MS for task in worker vector
			//	O(nMin)
			MSPStructType cMSP_S;
			computeKadaneForVector(vWS[tid]._vKadane,vWS[tid]._vlen,cMSP_S);
			// update best MSP per worker
			if (vWS[tid]._MSP.sum < cMSP_S.sum)
			{
				vWS[tid]._MSP.x0	= iMax0;		vWS[tid]._MSP.x1	= iMax1;
				vWS[tid]._MSP.y0	= cMSP_S.x0;	vWS[tid]._MSP.y1	= cMSP_S.x1;
				vWS[tid]._MSP.sum	= cMSP_S.sum;
			}
		}
	}
	else
	{// nRows < nCols
		//~~
		// compute prefixes on columns
		//	[in parallel]
		#pragma omp parallel for private(iC)
		for (iR=0; iR<nRows; iR++) for (iC=1; iC<nCols; iC++) matr[iR][iC] += matr[iR][iC-1];
		// compute kadane tasks
		//	[in parallel]
		int iMin,iMax0,iMax1;
		#pragma omp parallel for private(iMin,iMax0,iMax1)
		for (iT = 0; iT < nTasks; iT++)
		{
			int tid	= omp_get_thread_num();
			// fill worker vector from task for Kadane 1-D algorithm
			iMax0 = KTV_IndexFrom[iT];
			iMax1 = KTV_IndexFrom[iT] + KTV_RCInSpawn[iT]-1;
			if (iMax0)
				for (iMin = 0; iMin < nMin; iMin++)
					vWS[tid]._vKadane[iMin] = matr[iMin][iMax1] - matr[iMin][iMax0-1];
			else
				for (iMin = 0; iMin < nMin; iMin++)
					vWS[tid]._vKadane[iMin] = matr[iMin][iMax1];
			// compute Kadane 1-D MS for task in worker vector
			//	O(nMin);
			MSPStructType cMSP_S;
			computeKadaneForVector(vWS[tid]._vKadane,vWS[tid]._vlen,cMSP_S);
			// update best MSP per worker
			if (vWS[tid]._MSP.sum < cMSP_S.sum)
			{
				vWS[tid]._MSP.x0	= cMSP_S.x0;	vWS[tid]._MSP.x1	= cMSP_S.x1;
				vWS[tid]._MSP.y0	= iMax0;		vWS[tid]._MSP.y1	= iMax1;
				vWS[tid]._MSP.sum	= cMSP_S.sum;
			}
		}
	}
	// reduce MSP solution
	//	as best and smallest MS
	for (iW = 0; iW < nW; iW++)
		if (mspSolution.sum < vWS[iW]._MSP.sum)
			memcpy(&mspSolution,&vWS[iW]._MSP,sizeof(MSPStructType));
	// free space
	if (KTV_IndexFrom)	delete KTV_IndexFrom;
	if (KTV_RCInSpawn)	delete KTV_RCInSpawn;
	if (vWS)			delete [] vWS;

	return 0;
}
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
//main
int main( int argc, char * argv[] )
{
	//@@@
	int			returnCode	= 0;
	int			argi;
	int			nW			= atoi(argv[1]);
	char *		fileName	= NULL;
	//~~~~~~~~~~~~~~~~~~~
	// openMP init
	omp_set_dynamic(0);
	// set number of workers
	omp_set_num_threads(nW);
	//~~~~~~~~~~~~~~~~~~~
	for (argi = 2; argi < argc; argi++)
	{// for each file
		fileName	= argv[argi];
		char *		pStrFC		= NULL;
		//~~
		// get file content
		returnCode	= getFileContent(fileName,pStrFC);
		//~~
		// get matrix as vector
		int *		vMatr	= NULL;
		int			nR = 0, nC = 0, nLen = 0;
		if (!returnCode)
		{
			nR = getMatrixAsVectorFromString( pStrFC, vMatr, nLen);
			if (pStrFC)	delete pStrFC;
		}
		//~~
		// compute MSP
		MSPStructType cMSP;
		if (!returnCode)
		{
			nC = nLen/nR;
			//--
			int ** matr = new int*[nR];
			int iR;
			for (iR = 0; iR < nR; iR++)
					matr[iR] = vMatr + nC*iR;
			//--
			returnCode	= computeMSPInParallel(nW,matr,nR,nC,cMSP);
			if (matr)	delete matr;
		}
		if (vMatr)	delete vMatr;
		// print best smallest MS
		if (!returnCode)	printf("%d %d %d %d\n",cMSP.x0,cMSP.y0,cMSP.x1,cMSP.y1);
		else printf("\n");
	}
	//@@@
	//getchar();

    return 0;
}
