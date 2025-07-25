#include "base.h"
#include "util.h"
#include "vec.h"
#include "mat.h"
#include "kvp.h"
using namespace std;
int main()
{
	double f = 3;
	vec<double> v(3);
	v.set(0,1); v.set(1,10); v.set(2,20);
	kvp<double,vec<double>> p(f,v);
	v.set(0,11); v.set(1,101); v.set(2,201);
	cout << p.first() << endl;
	p.second().print();
	kvp<vec<double>,double>  s =p.swap();
	cout << s.second() << endl;
	s.first().print();
	v.print();
	kvp< kvp< vec<double> , double > , double > q(s,f);
	cout << q.second() << endl;
	cout << q.first().second() << endl;
	q.first().first().print();
}
