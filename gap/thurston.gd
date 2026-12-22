#############################################################################
##
#W thurston.gd                                              Laurent Bartholdi
##
#Y Copyright (C) 2011-2013, Laurent Bartholdi
##
#############################################################################
##
##  Thurston's algorithm
##
#############################################################################

## <#GAPDoc Label="Thurston">
DeclareGlobalFunction("NormalizedP1Map");
DeclareProperty("IsBicritical", IsObject);
## <ManSection>
##   <Func Name="NormalizedP1Map" Arg="f M param"/>
##   <Returns>[A canonical conjugate of <A>f</A>,the conjugator].</Returns>
##   <Description>
##     The last argument <A>param</A> is either <C>IsPolynomial</C>,
##     <C>IsBicritical</C> or a positive integer.
##
##     <P/> In the first case, the map <A>f</A> is assumed conjugate to
##     a polynomial. It is conjugated by a Möbius transformation that makes
##     it a <E>centered</E> polynomial, namely a polynomial of the form
##     <M>z^d+a_{d-2}z^{d-2}+\dots+a_0</M>.
##
##     <P/> In the second case, the map <A>f</A> is assumed to have only two
##     critical values; it is normalized as <M>(az^d+b)/(cz^d+e)</M>.
##
##     <P/> In the third case, the map <A>f</A> is assumed to have degree
##     <M>2</M>; it is normalized in the form <M>1+a/z+b/z^2</M>, such that
##     <M>0</M> is on a cycle of length <A>param</A>.
##   </Description>
## </ManSection>
##
DeclareOperation("ThurstonAlgorithm", [IsSphereMachine]);
## <ManSection>
##   <Oper Name="ThurstonAlgorithm" Arg="m"/>
##   <Returns>rec(map := f, machine := M, markedsphere := s).</Returns>
##   <Description>
##     This command runs Thurston's algorithm on the sphere machine
##     <A>m</A>. It either returns a record with the P1 map <C>f</C> to
##     which the algorithm converged, as well as the marked sphere with
##     <C>f</C>'s post-critical set and a simplified machine equivalent to
##     <A>m</A>; or a record returned by <Ref Oper="ThurstonObstruction"/>.
##   </Description>
## </ManSection>
##
DeclareOperation("SpiderAlgorithm", [IsFRMachine]);
## <ManSection>
##   <Oper Name="SpiderAlgorithm" Arg="m"/>
##   <Returns>rec(...) or <K>fail</K>.</Returns>
##   <Description>
##     This command runs a symbolic algorithm on the FR machine <A>m</A>,
##     attempting to interpret it as a polynomial sphere machine.
##     It either returns <List>
##     <Mark><K>fail</K></Mark>
##       <Item>if <A>m</A> is not a sphere biset;</Item>
##     <Mark><C>rec(minimal := true, machine, supportingangles, rayperiod, ordering, niter, transformation)</C></Mark>
##       <Item>if <A>m</A> is a sphere biset with no obstruction; then <C>machine</C> is a polynomial sphere machine equivalent to <A>m</A>, <C>supportingangles</C> is a list of supporting rays in the sense of Poirier, see <Ref Oper="SupportingRays"/>; <C>rayperiod</C> gives the periods of the rays, <C>niter</C> is the number of iterations needed to produce the machine, and <C>transformation</C> is the isomorphism between the fundamental groups of the old and new machines;</Item>
##     <Mark><C>rec(minimal := false, machine, submachine, homomorphism, relation, niter, transformation)</C></Mark>
##       <Item>if <A>m</A> is a sphere biset with an obstruction; then <C>submachine</C> is the submachine obtained after removing the obstruction a sphere biset, <C>homomorphism</C> is the inclusion of the submachine's stateset into that of <C>machine</C>, <C>relation</C> is an equivalence relation describing which points coalesce, and the other parameters are as above.</Item>
##     </List>
##   </Description>
## </ManSection>
##
DeclareOperation("P1MapBySphereMachine", [IsSphereMachine]);
## <ManSection>
##   <Oper Name="P1MapBySphereMachine" Arg="m"/>
##   <Returns>Either a map or an obstruction.</Returns>
##   <Description>
##     This command returns either the map computed by
##     <Ref Oper="ThurstonAlgorithm"/> or a Thurston obstruction.
##
##   <P/> It runs a modification of Hubbard and Schleicher's
##   "spider algorithm" <Cite Key="MR1315537"/> on the sphere machine <A>m</A>.
##
##   <P/> The command accepts the following options, to return a map in a given normalization: <List>
##   <Mark><C>P1MapBySphereMachine(m:param:=IsPolynomial)</C></Mark>
##         <Item>returns <M>f=z^d+A_{d-2}z^{d-2}+\cdots+A_0</M>;</Item>
##   <Mark><C>P1MapBySphereMachine(m:param:=IsBicritical)</C></Mark>
##         <Item>returns <M>f=((pz+q)/(rz+s)^d</M>, with
##               <M>1</M>postcritical;</Item>
##   <Mark><C>P1MapBySphereMachine(m:param:=n)</C></Mark>
##         <Item>returns <M>f=1+a/z+b/z^2</M> or <M>f=a/(z^2+2z)</M>
##               if <C>n=2</C>.</Item>
##   </List>
## <Example><![CDATA[
## gap> m := PolynomialSphereMachine(2,[1/3],[]);
## <FR machine with alphabet [ 1, 2 ] on Group( [ f1, f2, f3 ] )/[ f3*f2*f1 ]>
## gap> P1MapBySphereMachine(m);
## 0.866025*z^2+(-1)*z+(-0.288675)
## ]]></Example>
##   </Description>
## </ManSection>
##
DeclareOperation("ThurstonMatrix", [IsSphereMachine,IsMulticurve]);
## <ManSection>
##   <Oper Name="ThurstonMatrix" Arg="m multicurve"/>
##   <Returns>The transition matrix of the multicurve.</Returns>
##   <Description>
##     This command computes the iterated preimages of the multicurve
##     <A>multicurve</A> till it obtains a backwards-invariant multicurve
##     or some preimages intersect. In the latter case, <K>fail</K> is returned,
##     while in the former case the Thurston matrix of the multicurve is
##     returned.
## <Example><![CDATA[
## gap> r := PolynomialSphereMachine(2,[],[1/6]);;
## gap> F := StateSet(r);;
## gap> twist := GroupHomomorphismByImages(F,F,GeneratorsOfGroup(F),[F.1,F.2^(F.3*F.2),F.3^F.2,F.4]);;
## gap> SupportingRays(r*twist^-1);
## rec( machine := <FR machine with alphabet [ 1, 2 ] on F/[ f4*f1*f2*f3 ]>,
##      twist := [ f1, f2, f3, f4 ] -> [ f1, f3^-1*f2*f3, f3^-1*f2^-1*f3*f2*f3, f4 ],
##      obstruction := "Dehn twist" )
## gap> ThurstonMatrix(last.machine,[ConjugacyClass(F.2*F.3)]);
## [ [ 1 ] ]
## ]]></Example>
##   </Description>
## </ManSection>
##
DeclareOperation("ThurstonObstruction", [IsSphereMachine,IsMarkedSphere]);
## <ManSection>
##   <Oper Name="ThurstonObstruction" Arg="m sphere"/>
##   <Returns>rec(multicurve := mc, matrix := m) or <K>fail</K>.</Returns>
##   <Description>
##     This command tries to find a Thurston obstruction (multicurve such
##     that its Thurston matrix has spectral radius at least <M>1</M>);
##     it either returns <K>fail</K> if the search was inconclusive, or
##     a record describing the obstruction.
##
##     <P/> The obstruction is searched for by considering small subtrees of
##     the minimal spanning tree of <A>sphere</A>, computing loops surrounding
##     these subtrees, and saturating them into a multicurve by taking their
##     iterated preimages, see <Ref Oper="ThurstonMatrix"/>.
##   </Description>
## </ManSection>
## <#/GAPDoc>

# cui example:
#gap> s := NewSphereMachine("g0=<,g0,,,,,,g1^-1,,g0^-1,,,g8^-1>(1,2)(3,5,4)(6,7)(8,9,10,13)(11,12)",
#> "g1=<g0^-1,,,,,,,,g1,,,g0,>(1,8,12,5)(2,3)(4,10,7)(6,9)(11,13)",
#> "g8=<,,,,g0^-1,,,,,,g0,g8,>(1,3)(2,4,6,8)(5,11,10)(7,9)(12,13)","g0*g1*g8");

# pilgrim example:
#gap> p := NewSphereMachine("a=<c^-1,,,,c>(1,5)(2,4,3)","b=<,,,d,d^-1>(1,2)(4,5)","c=<a,,,a^-1,>(1,4)(2,3,5)","d=<b,,d,a,c>","d*c*b*a");
#E thurston.gd . . . . . . . . . . . . . . . . . . . . . . . . . . .ends here
