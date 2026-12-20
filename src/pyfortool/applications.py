"""
High-level FORTRAN code transformations.

Provides the Applications class for application-specific transformations
including profiling instrumentation, GPU optimization, and model-specific
code adaptations.

Key Features
------------
- DR_HOOK profiling instrumentation (add/remove)
- Budget diagnostic removal
- GPU stack allocation (AROME/MESO-NH models)
- Structure member inlining for performance
- PHYEX single-column mode adaptation
- Array dimension reduction
- Submodule generation for PHYEX

Classes
-------
Applications : Mixin class providing high-level transformations

Examples
--------
>>> pft = PYFT('input.F90')
>>> pft.addDrHook()  # Add timing instrumentation
>>> pft.deleteDrHook()  # Remove profiling
>>> pft.addStack('AROME', stopScopes)  # GPU stack allocation
>>> pft.convertTypesInCompute()  # Inline structure members
>>> pft.deleteNonColumnCallsPHYEX()  # Remove multi-column dependencies
"""

import copy
import os
import re

from pyfortool.util import debugDecor, alltext, n2name, isStmt, PYFTError, tag, noParallel
from pyfortool.expressions import (createExpr, createExprPart, createElem,
                                   simplifyExpr, createArrayBounds)
from pyfortool.tree import updateTree
from pyfortool.variables import updateVarList
from pyfortool import NAMESPACE
import pyfortool.pyfortool


def _literalIntegerPower(literal, powerList):
    """
    Return the integer power n (as an int) if the Fortran literal constant represents
    exactly one of the integer values listed in powerList, otherwise return None.
    :param literal: text of a Fortran literal constant used as exponent
                    (e.g. '2', '2.', '2.0', '0.2E1', '2._JPRB', '0.3', '3_JPIM', '0.3D0')
    :param powerList: list of the integer powers accepted
    """
    # Remove the kind parameter (e.g. 2._JPRB, 3_JPIM, 0.5_8)
    text = literal.strip().split('_')[0].upper().replace('D', 'E')
    try:
        value = float(text)
    except ValueError:
        return None
    if value.is_integer() and int(value) in powerList:
        return int(value)
    return None


# pylint: disable-next=unused-argument
def _loopVarPHYEX(lowerDecl, upperDecl, lowerUsed, upperUsed, name, index):
    """
    Try to guess the name of the variable to use for looping on indexes
    :param lowerDecl, upperDecl: lower and upper bounds as defined in the declaration statement
    :param lowerUsed, upperUsed: lower and upper bounds as given in the statement
    :param name: name of the array
    :param index: index of the rank
    :return: the variable name of False to discard this statement
    """
    if lowerUsed is not None and lowerUsed.upper() == 'IIJB' and \
       upperUsed is not None and upperUsed.upper() == 'IIJE':
        varName = 'JIJ'
    elif upperDecl is None or lowerDecl is None:
        varName = False
    elif upperDecl.upper() in ('KSIZE', 'KPROMA', 'KMICRO',
                               'IGRIM', 'IGACC', 'IGDRY', 'IGWET'):
        varName = 'JL'
    elif upperDecl.upper() in ('D%NIJT', 'IIJE') or lowerDecl.upper() in ('D%NIJT', 'IIJB') or \
            'D%NIJT' in upperDecl.upper() + lowerDecl.upper():
        # REAL, DIMENSION(MERGE(D%NIJT, 0, PARAMI%LDEPOSC)), INTENT(OUT) :: PINDEP
        varName = 'JIJ'
    elif upperDecl.upper() in ('IKB', 'IKE', 'IKT', 'D%NKT', 'KT') or \
            'D%NKT' in upperDecl.upper():
        # REAL, DIMENSION(MERGE(D%NIJT, 0, OCOMPUTE_SRC),
        #                 MERGE(D%NKT, 0, OCOMPUTE_SRC)), INTENT(OUT) :: PSIGS
        varName = 'JK'
    elif upperDecl.upper() == 'KSV' or lowerDecl.upper() == 'KSV':
        varName = 'JSV'
    elif upperDecl.upper() == 'KRR':
        varName = 'JRR'
    elif upperDecl.upper() in ('D%NIT', 'IIE', 'IIU') or lowerDecl.upper() == 'IIB' or \
            'D%NIT' in upperDecl.upper():
        varName = 'JI'
    elif upperDecl.upper() in ('D%NJT', 'IJE', 'IJU') or lowerDecl.upper() == 'IJB' or \
            'D%NJT' in upperDecl.upper():
        varName = 'JJ'
    else:
        varName = False
    return varName


class Applications():
    """
    High-level FORTRAN code transformations.

    Provides application-specific transformations for common patterns
    like DR HOOK instrumentation, stack allocation, and code optimization.
    """

    @debugDecor
    def splitModuleRoutineFile(self):
        """
        Split a file into separate files for each module and subroutine.

        Creates individual .F90 files for each program unit found
        in the input file.

        Examples
        --------
        >>> pft = PYFT('combined.F90')
        >>> pft.splitModuleRoutineFile()
        # Creates module.F90, subroutine.F90, etc.
        """
        for scope in self.getScopes(level=1, excludeContains=False, includeItself=True):
            with pyfortool.pyfortool.generateEmptyPYFT(
              scope.path.split(":")[1].lower() + ".F90") as file:
                file.extend(scope.findall('./{*}*'))
                if file[-1].tail is None:
                    file[-1].tail = '\n'
                file.write()

    @debugDecor
    def buildModi(self):
        """
        Build a modi_ interface file for the module.

        Creates a MODI_ file containing interface declarations for all
        subroutines and functions in the module.

        Examples
        --------
        >>> pft = PYFT('MODE_MODULENAME.F90')
        >>> pft.buildModi()
        # Creates modi_MODE_MODULENAME.F90
        """
        filename = self.getFileName()
        fortran = 'MODULE MODI_' + os.path.splitext(os.path.basename(filename))[0].upper() + \
                  '\nEND MODULE MODI_' + os.path.splitext(os.path.basename(filename))[0].upper()
        modi = pyfortool.pyfortool.generateEmptyPYFT(
            os.path.join(os.path.dirname(filename), 'modi_' + os.path.basename(filename)), fortran)
        module = modi.find('.//{*}program-unit')
        module.insert(1, createElem('C', text='!Automatically generated by PyForTool', tail='\n'))
        module.insert(2, createElem('implicit-none-stmt', text='IMPLICIT NONE', tail='\n'))
        interface = createElem('interface-construct')
        interface.append(createElem('interface-stmt', text='INTERFACE', tail='\n'))
        for scope in self.getScopes(level=1):
            prog = createElem('program-unit')
            prog.append(copy.deepcopy(scope[0]))
            for comments in scope.findall('./{*}C'):
                if '!$ACDC singlecolumn --nocreate-interface' in comments.text:
                    prog.append(createExpr('!$ACDC singlecolumn')[0])
                    break
            derived_types = set()
            for var in scope.varList:
                if var['arg'] and var['t'] and 'TYPE(' in var['t'].replace(' ', '').upper():
                    match = re.search(r'TYPE\s*\(\s*(\w+)\s*\)', var['t'], re.IGNORECASE)
                    if match:
                        derived_types.add(match.group(1).upper())
            for use in scope.findall('./{*}use-stmt'):
                imported = {}
                for use_n in use.findall('.//{*}use-N'):
                    name = n2name(use_n.find('.//{*}N'))
                    imported[name.upper()] = name
                needed_names = [imported[k] for k in (imported.keys() & derived_types)]
                if needed_names:
                    module_name = n2name(use.find('.//{*}module-N').find('.//{*}N'))
                    if len(needed_names) == len(imported):
                        prog.append(copy.deepcopy(use))
                    else:
                        only_list = ', '.join(sorted(needed_names))
                        prog.extend(createExpr('USE {}, ONLY: {}'.format(
                            module_name, only_list)))
            prog.append(createElem('implicit-none-stmt', text='IMPLICIT NONE', tail='\n'))
            for var in [var for var in scope.varList if var['arg'] or var['result']]:
                prog.append(createExpr(self.varSpec2stmt(var, True))[0])
            for external in scope.findall('./{*}external-stmt'):
                prog.append(copy.deepcopy(external))
            end = copy.deepcopy(scope[-1])
            end.tail = '\n'
            prog.append(end)
            interface.append(prog)
        interface.append(createElem('end-interface-stmt', text='END INTERFACE', tail='\n'))
        module.insert(3, interface)
        modi.write()
        modi.close()

    @debugDecor
    def deleteNonColumnCallsPHYEX(self, simplify=False):
        """
        Remove PHYEX routines not compatible with AROME single-column mode.

        Removes calls to PHYEX routines that have horizontal dependencies:
        - ROTATE_WIND
        - UPDATE_ROTATE_WIND
        - BL_DEPTH_DIAG_3D
        - TM06_H
        - TURB_HOR_SPLT

        Parameters
        ----------
        simplify : bool, optional
            If True, also remove variables that become unused.

        Examples
        --------
        >>> pft = PYFT('phys_meteo.F90')
        >>> pft.deleteNonColumnCallsPHYEX(simplify=True)
        """
        for subroutine in ('ROTATE_WIND', 'UPDATE_ROTATE_WIND', 'BL_DEPTH_DIAG_3D',
                           'TM06_H', 'TURB_HOR_SPLT'):
            # Remove call statements
            nb = self.removeCall(subroutine, simplify=simplify)
            # Remove use statement
            if nb > 0:
                for scope in self.getScopes():
                    scope.removeVar([v['n'] for v in scope.varList
                                     if v['n'] == subroutine and v['scopePath'] == scope.path],
                                    simplify=simplify)

    @debugDecor
    def removeExtraDOinMnhDoConcurrent(self):
        """
        in Meso-NH, !$mnh_do_concurrent directive works only if no DO/ENDDO is written within.
        DO loop instructions have been written in PHYEX common code within these directives
        to be able to be run in offline and IAL models without MNH_EXPAND scripts.
        This function removes these DO and END DO.
        It is used only when shipping the PHYEX version integrated into MesoNH.
        """
        scopes = self.getScopes()
        for scope in scopes:
            comments = scope.findall('.//{*}C')
            for coms in comments:
                if '!$mnh_do_concurrent' in coms.text:
                    par = scope.getParent(coms)
                    icom = list(par).index(coms)
                    mainDoConstruct = par[icom+1]
                    allDoConstructs = mainDoConstruct.findall('.//{*}do-construct')
                    allDoConstructs.append(mainDoConstruct)
                    for doConstruct in allDoConstructs:
                        for el in doConstruct:
                            if tag(el) == 'do-stmt' or tag(el) == 'end-do-stmt':
                                doConstruct.remove(el)

    @debugDecor
    def convertuseModuleToIncludes(self):
        """
        Convert USE MODULE, ONLY: ROUTINE into #include routine.intfb.h statement (ARPEGE style)

        RESTRICTION: ONLY must be present; only the first argument after only is checked. It is
        assumed that nothing else is imported from the module.
        """
        scopes = self.getScopes()
        if scopes[0].path.split('/')[-1].split(':')[1][:4] == 'MODD':
            return
        for scope in [scope for scope in scopes
                      if 'sub:' in scope.path and 'interface' not in scope.path]:
            routinesCalled = []
            use_stmts = scope.findall('.//{*}use-stmt')
            callStmts = scope.findall('.//{*}call-stmt')
            for call in callStmts:
                routinesCalled.append(
                    call.find('.//{*}procedure-designator/{*}named-E/{*}N/{*}n').text)
            for use_stmt in use_stmts:
                # Check if this is a USE statement with ONLY clause and takes the 1st argument
                if 'ONLY' in use_stmt[0].tail.upper():
                    routine_name = use_stmt.find('.//{*}use-N/{*}N/{*}n').text
                    if routine_name in routinesCalled:
                        # remove the USE MODULE, ONLY: ROUTINE statement
                        self.removeStmtNode(use_stmt, simplifyVar=False, simplifyStruct=False)
                        # add the #include routine.intfb.h statement
                        includeNode = createElem('include')
                        includeNode.text = '#include "'
                        includeNode.append(
                            createElem('filename', text=routine_name.lower()+'.intfb.h"'))
                        includeNode.tail = "\n"
                        scope.insertStatement(includeNode, first=True)

    @debugDecor
    def convertTypesInCompute(self):
        """
        Inline structure member accesses in compute statements.

        Converts TYPE%VAR access patterns into single local variables
        to improve performance by reducing pointer dereferences.

        Transformation Examples
        ----------------------
        Simple member access:
        - ZA = 1 + CST%XG => ZA = 1 + XCST_G

        Array member access:
        - ZA = 1 + PARAM_ICE%XRTMIN(3) => ZA = 1 + XPARAM_ICE_XRTMIN3

        Full array member:
        - ZRSMIN(1:KRR) = ICED%XRTMIN(1:KRR) => ZRSMIN(1:KRR) = ICEDXRTMIN1KRR(1:KRR)

        Conditional:
        - IF(TURBN%CSUBG_MF_PDF=='NONE') => IF(CTURBNSUBG_MF_PDF=='NONE')

        Limitations
        -----------
        - Only handles single-level structure access (not TOTO%CST%XG)
        - Does not handle arrays with deferred shapes
        - Type components must have known dimensions
        """
        def _getShapeFromLHS(aStmt, scope):
            """
            Get array shape from the LHS variable declaration.
            """
            e1 = aStmt[0]
            varNode = e1.find('.//{*}N/{*}n')
            if varNode is None:
                return None
            varDesc = scope.varList.findVar(varNode.text)
            if varDesc is None or not varDesc.get('as') or len(varDesc['as']) == 0:
                return None
            return varDesc['as']

        def convertOneType(component, newVarList, scope, aStmt=None):
            # 1) Build the name of the new variable
            objType = scope.getParent(component, 2)  # The object STR%VAR
            objTypeStr = alltext(objType).upper()
            namedENn = objType.find('.//{*}N/{*}n')
            structure = namedENn.text
            variable = component.find('.//{*}ct').text.upper()
            if variable[0] == "T":
                return  # Exclude variables of the type "Type"
            # If the variable is an array with index selection
            # such as ICED%XRTMIN(1:KRR)
            arrayIndices = ''
            arrayRall = objType.findall('.//{*}array-R')
            if len(arrayRall) > 0:
                arrayR = copy.deepcopy(arrayRall[0])  # Save for the declaration
                txt = alltext(arrayR).replace(',', '')
                txt = txt.replace(':', '')
                txt = txt.replace('(', '')
                txt = txt.replace(')', '')
                arrayIndices = arrayIndices + txt
            elif len(objType.findall('.//{*}element-LT')) > 0:
                # Case with single element such as ICED%XRTMIN(1)
                # Check if all elements are numeric constants
                elements = []
                for elem in objType.findall('.//{*}element'):
                    txt = alltext(elem)
                    elements.append(txt)
                    arrayIndices = arrayIndices + txt
            newName = variable[0] + structure + variable[1:] + arrayIndices
            newName = newName.upper()

            # 2) Replace the namedE>N>n by the newName and delete R-LT
            # except for array with index selection (R-LT is moved)
            namedENn.text = newName
            objType.remove(objType.find('.//{*}R-LT'))
            if len(arrayRall) > 0:
                objType.insert(1, arrayR)

            # 3) Add to the list of not already present for declaration
            if newName not in newVarList:
                if len(arrayRall) == 0:
                    newVarList[newName] = (None, objTypeStr)
                else:
                    newVarList[newName] = (arrayR, objTypeStr)

        scopes = self.getScopes()
        if scopes[0].path.split('/')[-1].split(':')[1][:4] == 'MODD':
            return
        for scope in [scope for scope in scopes
                      if 'sub:' in scope.path and 'interface' not in scope.path]:
            newVarList = {}
            for ifStmt in (scope.findall('.//{*}if-then-stmt') +
                           scope.findall('.//{*}else-if-stmt') +
                           scope.findall('.//{*}where-stmt')):
                compo = ifStmt.findall('.//{*}component-R')
                if len(compo) > 0:
                    for elcompo in compo:
                        convertOneType(elcompo, newVarList, scope)

            for aStmt in scope.findall('.//{*}a-stmt'):
                # Exclude statements in which the component-R is in E1
                # (e.g. PARAMI%XRTMIN(4) = 2)
                if len(aStmt[0].findall('.//{*}component-R')) == 0:  # E1 is the first son of aStmt
                    compoE2 = aStmt.findall('.//{*}component-R')
                    if len(compoE2) > 0:
                        # Exclude stmt from which E2 has only 1 named-E/{*}N/{*}n e.g. IKB = D%NKB
                        #  warning, it does not handle yet op in simple statement
                        #  such as ZEXPL = 1.- TURBN%XIMPL
                        # Include stmt from which E2 has 1 named-E/{*}N/{*}n AND E1 is an array;
                        # e.g. ZDELTVPT(JIJ,JK)=CSTURB%XLINF
                        nbNamedEinE2 = len(aStmt.findall('.//{*}E-2')[0].findall('.//{*}named-E/' +
                                                                                 '{*}N/{*}n'))
                        if nbNamedEinE2 > 1 or nbNamedEinE2 == 1 and \
                           len(aStmt[0].findall('.//{*}R-LT')) == 1:
                            for elcompoE2 in compoE2:
                                convertOneType(elcompoE2, newVarList, scope,
                                               aStmt=aStmt)

            # For converted variables (= newVarList), look for possible affection
            # If found, add an extra affection for the new variables
            for aStmt in scope.findall('.//{*}a-stmt'):
                # statements in which the component-R is in E1
                if len(aStmt[0].findall('.//{*}component-R')) > 0:
                    # E1 where the conversion will be applied
                    for el in newVarList.items():
                        if alltext(aStmt[0]) == el[1][1]:
                            stmtAffect = createExpr(el[0] + "=" + alltext(aStmt[0]))
                            par = scope.getParent(aStmt)
                            iExtra = 0
                            if tag(par[list(par).index(aStmt)+1]) == 'C':
                                iExtra = 1
                            par.insert(list(par).index(aStmt)+1+iExtra, stmtAffect[0])
                            break

            # Add the declaration of the new variables and their affectation
            for el, var in newVarList.items():
                if el[0].upper() == 'X' or el[0].upper() == 'P' or el[0].upper() == 'Z':
                    varType = 'REAL'
                elif el[0].upper() == 'L' or el[0].upper() == 'O':
                    varType = 'LOGICAL'
                elif el[0].upper() == 'N' or el[0].upper() == 'I' or el[0].upper() == 'K':
                    varType = 'INTEGER'
                elif el[0].upper() == 'C':
                    varType = 'CHARACTER(LEN=LEN(' + var[1] + '))'
                else:
                    raise PYFTError('Case not implemented for the first letter of the newVarName ' +
                                    el + ' in convertTypesInCompute')
                varArray = ''
                # Handle the case the variable is an array
                if isinstance(var[0], list):
                    # 4-tuple: shape derived from LHS variable declaration
                    memberShape = var[0]
                    varArray = ', DIMENSION('
                    for i, bound in enumerate(memberShape):
                        if i > 0:
                            varArray += ','
                        if bound[1]:
                            varArray += bound[1]
                        elif bound[0]:
                            varArray += bound[0]
                        else:
                            varArray += ':'
                    varArray += ')'
                elif var[0]:
                    varArray = ', DIMENSION('
                    for i, sub in enumerate(var[0].findall('.//{*}section-subscript')):
                        if len(sub.findall('.//{*}upper-bound')) > 0:
                            dimSize = simplifyExpr(
                                          alltext(sub.findall('.//{*}upper-bound')[0]) +
                                          '-' + alltext(sub.findall('.//{*}lower-bound')[0]) +
                                          ' + 1')
                        elif len(sub.findall('.//{*}lover-bound')) > 0:
                            dimSize = simplifyExpr(alltext(sub.findall('.//{*}lower-bound')[0]))
                        else:  # Case XRTMIN(:)
                            dimSize = 'SIZE(' + var[1] + ',' + str(i+1) + ')'
                        varArray = ', DIMENSION(' + dimSize + ','
                    varArray = varArray[:-1] + ')'
                scope.addVar([[el, varType + varArray + ' :: ' + el, None]])

                # Affectation
                if isinstance(var[0], list):
                    # 4-tuple: use structure%variable as RHS
                    stmtAffect = createExpr(el + "=" + var[2] + '%' + var[3])[0]
                else:
                    stmtAffect = createExpr(el + "=" + var[1])[0]
                scope.insertStatement(scope.indent(stmtAffect), first=True)

    @debugDecor
    def deleteDrHook(self, simplify=False):
        """
        Remove DR_HOOK instrumentation.

        Removes all DR_HOOK calls and optionally removes related variables:
        ZHOOK_HANDLE, DR_HOOK, LHOOK, YOMHOOK, JPRB, PARKIND1

        Parameters
        ----------
        simplify : bool, optional
            If True, also remove unused DR_HOOK-related variables.

        Examples
        --------
        >>> pft = PYFT('instrumented.F90')
        >>> pft.deleteDrHook(simplify=True)
        """
        self.removeCall('DR_HOOK', simplify=simplify)

    @debugDecor
    def addDrHook(self):
        """
        Add DR_HOOK profiling calls to all subroutines and functions.

        Adds timing instrumentation using the FHOOK profiling system.
        For each routine, inserts:
        - USE statement for YOMHOOK module
        - ZHOOK_HANDLE variable declaration
        - CALL DR_HOOK at routine start (if LHOOK)
        - CALL DR_HOOK at routine end (if LHOOK)

        Examples
        --------
        >>> pft = PYFT('mycode.F90')
        >>> pft.addDrHook()
        """
        for scope in [scope for scope in self.getScopes()
                      if scope.path.split('/')[-1].split(':')[0] in ('func', 'sub') and
                      (len(scope.path.split('/')) == 1 or
                       scope.path.split('/')[-2].split(':')[0] != 'interface')]:
            name = scope.path.split(':')[-1].upper()
            # Add USE YOMHOOK,    ONLY: LHOOK, DR_HOOK, JPHOOK
            scope.addModuleVar([['YOMHOOK', ['LHOOK', 'DR_HOOK', 'JPHOOK']]])
            # REAL(KIND=JPHOOK) :: ZHOOK_HANDLE
            scope.addVar([['ZHOOK_HANDLE', 'REAL(KIND=JPHOOK) :: ZHOOK_HANDLE', None]])
            # Insert IF (LHOOK) CALL DR_HOOK('XXnameXX', 0, ZHOOK_HANDLE)
            scope.insertStatement(createExpr(f"IF (LHOOK) CALL DR_HOOK('{name}', " +
                                             "0, ZHOOK_HANDLE)")[0], True)
            # Insert IF (LHOOK) CALL DR_HOOK('XXnameXX', 1, ZHOOK_HANDLE)
            endStr = f"IF (LHOOK) CALL DR_HOOK('{name}', 1, ZHOOK_HANDLE)"
            scope.insertStatement(createExpr(endStr)[0], False)
            for ret in scope.findall('.//{*}return-stmt'):
                par = scope.getParent(ret)
                par.insert(list(par).index(ret), createExpr(endStr)[0])

    @debugDecor
    def deleteBudgetDDH(self, simplify=False):
        """
        Remove budget diagnostic calls and flag checks.

        Removes budget-related profiling calls:
        - BUDGET_STORE_INIT_PHY
        - BUDGET_STORE_END_PHY
        - BUDGET_STORE_ADD_PHY
        - TBUDGETS
        - All BUDGET_* flag conditionals set to .FALSE.

        Parameters
        ----------
        simplify : bool, optional
            If True, also remove unused budget-related variables.

        Examples
        --------
        >>> pft = PYFT('profiled.F90')
        >>> pft.deleteBudgetDDH()
        """
        self.removeCall('BUDGET_STORE_INIT_PHY', simplify=simplify)
        self.removeCall('BUDGET_STORE_END_PHY', simplify=simplify)
        self.removeCall('BUDGET_STORE_ADD_PHY', simplify=simplify)
        self.removeCall('TBUDGETS', simplify=simplify)
        flagTorm = ['BUCONF%LBUDGET_SV', 'BUCONF%LBUDGET_TKE', 'BUCONF%LBUDGET_TH',
                    'BUCONF%LBUDGET_RI', 'BUCONF%LBUDGET_RV', 'BUCONF%LBUDGET_RG',
                    'BUCONF%LBUDGET_RS', 'BUCONF%LBUDGET_RH', 'BUCONF%LBUDGET_RR',
                    'BUCONF%LBUDGET_RC', 'BUCONF%LBUDGET_U', 'BUCONF%LBUDGET_V',
                    'BUCONF%LBUDGET_W']
        self.setFalseIfStmt(flagTorm, simplify=simplify)

    @debugDecor
    def deleteRoutineCallsMesoNHGPU(self, simplify=True):
        """
        Remove Calls to routines not compatible with Méso-NH on GPU
        e.g. CALL within a DO loop
        e.g. OCND2 in condensation uses a CALL ICECLOUD and fonctions within computations
        If Simplify is True, also remove all variables only needed for these calls
        :param simplify : if True, remove variables that are now unused
        """
        self.setFalseIfStmt('OCND2', simplify=simplify)

    @debugDecor
    def addSubmodulePHYEX(self):
        """
        Convert MODULE to SUBMODULE statements and add INTERFACE of SUBROUTINEs of PHYEX
        ==> Applied only on MODE_
        ==> Not applied :
            - if an INTERFACE already exists
            - if no subroutine is present in the module
            - to CONTAINS routines
        1) Create interface statement if any
        2) Add subroutines declaration (with MODULE statement)
        3) Add SUBMODULE statements and convert SUBROUTINE to MODULE SUBROUTINE statements
        """
        scopes = self.getScopes()
        modScope = scopes[0]  # Module is the first scope
        # Save the module for later duplications
        oldModNode = self.find('.//{*}program-unit')
        modNode = copy.deepcopy(self.find('.//{*}program-unit'))

        interfaceStmt = self.findall('.//{*}interface-stmt')
        subStmt = self.findall('.//{*}subroutine-stmt')

        if modScope.path.split('/')[-1].split(':')[1][:4] == 'MODE' and \
                len(interfaceStmt) == 0 and len(subStmt) > 0:
            moduleName = modScope.path.split('/')[-1].split(':')[1][:]
            # Creation of the module MODE_XXX with subroutines interfaces
            newMod = createElem('program-unit', text='MODULE ' + moduleName, tail='\n')
            newMod.text += '\n'
            newMod.append(createElem('implicit-none-stmt', text='IMPLICIT NONE', tail='\n'))
            interfaceStmt = createElem('interface-construct')
            interfaceStmt.append(createElem('interface-stmt', text='INTERFACE', tail='\n'))
            interfaceStmt.append(createElem('end-interface-stmt', text='END INTERFACE', tail='\n'))
            newMod.append(interfaceStmt)

            # For all subroutines/functions, copy the declaration into the interface construct
            subsModified = []
            for scope in scopes[1:]:
                # exclude contained subroutines (sub:sub)
                if sum('sub' in s for s in scope.path.split('/')) == 1:
                    subsModified.append(scope.path.split('/')[-1].split(':')[1][:])
                    subroutineDecl = createElem('module-unit')
                    # MODULE SUBROUTINE statement
                    subroutineStmt = copy.deepcopy(scope[0])
                    declType = subroutineStmt.text  # FUNCTION or SUBROUTINE
                    prefix = createElem('prefix')
                    prefix.text = 'MODULE'
                    subroutineStmt.text = ''
                    subroutineStmt.insert(0, prefix)
                    prefix.tail = ' ' + declType
                    subroutineDecl.append(subroutineStmt)
                    # USE statements
                    for use in scope.findall('.//{*}use-stmt'):
                        subroutineDecl.append(copy.deepcopy(use))
                    subroutineDecl.append(createElem('implicit-none-stmt', text='IMPLICIT NONE',
                                                     tail='\n'))
                    # Variables declarations
                    for var in [var for var in scope.varList if var['arg'] or var['result']]:
                        subroutineDecl.append(createExpr(self.varSpec2stmt(var, True))[0])
                    for external in scope.findall('./{*}external-stmt'):
                        subroutineDecl.append(copy.deepcopy(external))
                    if 'SUBROUTINE' in declType:
                        endStmt = createElem('end-subroutine-stmt')
                        declName = subroutineStmt.find('./{*}subroutine-N/{*}N/{*}n').text
                    elif 'FUNCTION' in declType:
                        endStmt = createElem('end-function-stmt')
                        declName = subroutineStmt.find('./{*}function-N/{*}N/{*}n').text
                    else:
                        raise PYFTError('declType in addSubmodulePHYEX not handled')

                    endStmt.text = 'END ' + declType + declName + '\n'
                    subroutineDecl.append(endStmt)
                    interfaceStmt.insert(1, subroutineDecl)

            # Add the new module with interfaces only
            newMod.append(createElem('end-program-unit', text='END MODULE ' + moduleName,
                                     tail='\n'))
            self[0].insert(0, newMod)  # pylint: disable=unsubscriptable-object

            # Convert the old modules statement to SUBMODULE (ancestor) SubmoduleName
            progUnit = createElem('program-unit')
            # <f:submodule-stmt>SUBMODULE (
            # 	<f:parent-identifier>
            # 		<f:ancestor-module-N>
            # 			<f:n>MODE_SHUMAN_PHY</f:n>
            # 		</f:ancestor-module-N>
            # 	</f:parent-identifier>)
            # 	<f:submodule-module-N>
            # 		<f:n>SMODE_SHUMAN_PHY</f:n>
            # 	</f:submodule-module-N>
            # </f:submodule-stmt>
            submoduleStmt = createElem('submodule-stmt', text='SUBMODULE (')
            parentId = createElem('parent-identifier')
            parentId.tail = ') '
            ancestorModule = createElem('ancestor-module-N')
            ancestorModuleN = createElem('n', text=moduleName)
            ancestorModule.append(ancestorModuleN)
            parentId.append(ancestorModule)
            submoduleStmt.append(parentId)
            submoduleModule = createElem('submodule-module-N')
            submoduleModuleN = createElem('n', text='S' + moduleName, tail='\n')
            submoduleModule.append(submoduleModuleN)
            submoduleStmt.append(submoduleModule)
            progUnit.append(submoduleStmt)

            # END SUBMODULE statement
            endSubmoduleStmt = createElem('end-submodule-stmt', text='END SUBMODULE ')
            submoduleN = createElem('submodule-N')
            submoduleNN = createElem('N')
            submoduleNNn = createElem('n', text='S' + moduleName, tail='\n')
            submoduleNN.append(submoduleNNn)
            submoduleN.append(submoduleNN)
            endSubmoduleStmt.append(submoduleN)

            progUnit.append(endSubmoduleStmt)
            progUnit.append(createElem('end-program-unit'))

            # Copy the module content into the submodules
            #   Remove end-module-stmt (and module-stmt is not)
            modStmt = modNode.find('.//{*}module-stmt')
            modEndStmt = modNode.find('.//{*}end-module-stmt')
            modNode.remove(modStmt)
            modNode.remove(modEndStmt)

            #   Remove possible PUBLIC and PRIVATE statements
            publicStmts = modNode.findall('.//{*}public-stmt')
            privateStmts = modNode.findall('.//{*}private-stmt')
            if len(publicStmts) > 0:
                for publicStmt in publicStmts:
                    modNode.remove(publicStmt)
            if len(privateStmts) > 0:
                for privateStmt in privateStmts:
                    modNode.remove(privateStmt)

            #   And Change the subroutine statements to module-subroutine statements
            subroutines = modNode.findall('.//{*}subroutine-stmt')
            for sub in subroutines:
                if sub.find('.//{*}N/{*}n').text in subsModified:
                    prefix = createElem('prefix')
                    prefix.text = 'MODULE'
                    sub.text = ''
                    sub.insert(0, prefix)
                    prefix.tail = ' SUBROUTINE '
            progUnit.insert(1, modNode)

            self.insert(1, progUnit)

            # Remove the old module
            self.remove(oldModNode)

    @debugDecor
    def addMPPDB_CHECKS(self, printsMode=False):

        """
        Add MPPDB_CHEKS on all intent REAL arrays on subroutines.
        ****** Not applied on modd_ routines. ********
        Handle optional arguments.
        Example, for a BL89 routine with 4 arguments, 1 INTENT(IN),
                 2 INTENT(INOUT), 1 INTENT(OUT), it produces :
        IF (MPPDB_INITIALIZED) THEN
          !Check all IN arrays
          CALL MPPDB_CHECK(PZZ, "BL89 beg:PZZ")
          !Check all INOUT arrays
          CALL MPPDB_CHECK(PDZZ, "BL89 beg:PDZZ")
          CALL MPPDB_CHECK(PTHVREF, "BL89 beg:PTHVREF")
        END IF
        ...
        IF (MPPDB_INITIALIZED) THEN
          !Check all INOUT arrays
          CALL MPPDB_CHECK(PDZZ, "BL89 end:PDZZ")
          CALL MPPDB_CHECK(PTHVREF, "BL89 end:PTHVREF")
          !Check all OUT arrays
          CALL MPPDB_CHECK(PLM, "BL89 end:PLM")
        END IF
        param printsMode: if True, instead of CALL MPPDB_CHECK, add fortran prints for debugging
        """
        def addPrints_statement(var, typeofPrints='minmax'):
            ifBeg, ifEnd = '', ''
            if var['as']:  # If array
                varName = var['n']
                if typeofPrints == 'minmax':
                    strMSG = f'MINMAX {varName} = \",MINVAL({varName}), MAXVAL({varName})'
                elif typeofPrints == 'shape':
                    strMSG = f'SHAPE {varName} = \",SHAPE({varName})'
                else:
                    raise PYFTError('typeofPrints is either minmax or shape in addPrints_statement')
            else:
                strMSG = var['n'] + ' = \",' + var['n']
            if var['opt']:
                ifBeg = ifBeg + 'IF (PRESENT(' + var['n'] + ')) THEN\n '
                ifEnd = ifEnd + '\nEND IF'
            return createExpr(ifBeg + "print*,\"" + strMSG + ifEnd)[0]

        def addMPPDB_CHECK_statement(var, subRoutineName, strMSG='beg:'):
            ifBeg, ifEnd, addD, addLastDim, addSecondDimType = '', '', '', '', ''
            # Test if the variable is declared with the PHYEX D% structure,
            # in that case, use the PHYEX MPPDB_CHECK interface
            if var['as'][0][1]:  # If not NoneType
                if 'D%NIJT' in var['as'][0][1]:
                    addD = 'D,'
                    if len(var['as']) == 2:
                        # This handle 2D arrays with the last dim either D%NKT or anything else.
                        addLastDim = ', ' + var['as'][1][1]
                    if len(var['as']) >= 2:
                        # This adds information on the type of the second dimension :
                        # is it the vertical one or not, to remove extra points
                        if 'D%NK' in var['as'][1][1]:
                            addSecondDimType = ',' + '''"VERTICAL"'''
                        else:
                            addSecondDimType = ',' + '''"OTHER"'''
                if 'MERGE' in var['as'][-1][1]:  # e.g. MERGE(D%NKT,0,OCLOUDMODIFLM)
                    keyDimMerge = var['as'][-1][1].split(',')[2][:-1]  # e.g. OCLOUDMODIFLM
                    ifBeg = 'IF (' + keyDimMerge + ') THEN\n'
                    ifEnd = '\nEND IF\n'
            if var['opt']:
                ifBeg = ifBeg + 'IF (PRESENT(' + var['n'] + ')) THEN\n IF (SIZE(' + \
                        var['n'] + ',1) > 0) THEN\n'
                ifEnd = ifEnd + '\nEND IF\nEND IF'
            argsMPPDB = var['n'] + ", " + "\"" + subRoutineName + " " + strMSG+var['n'] + "\""
            return createExpr(ifBeg + "CALL MPPDB_CHECK(" + addD + argsMPPDB +
                              addLastDim + addSecondDimType + ")" + ifEnd)[0]
        scopes = self.getScopes()
        if scopes[0].path.split('/')[-1].split(':')[1][:4] == 'MODD':
            return
        for scope in scopes:
            # Do not add MPPDB_CHEKS to :
            # - MODULE or FUNCTION object,
            # - interface subroutine from a MODI
            # but only to SUBROUTINES
            if 'sub:' in scope.path and 'func' not in scope.path and 'interface' not in scope.path:
                subRoutineName = scope.path.split('/')[-1].split(':')[1]

                # Look for all intent arrays only
                arraysIn, arraysInOut, arraysOut = [], [], []
                if not printsMode:
                    for var in scope.varList:
                        if var['arg'] and var['as'] and 'TYPE' not in var['t'].upper() and \
                           'REAL' in var['t'].upper() and var['scopePath'] == scope.path:
                            if var['i'] == 'IN':
                                arraysIn.append(var)
                            if var['i'] == 'INOUT':
                                arraysInOut.append(var)
                            if var['i'] == 'OUT':
                                arraysOut.append(var)
                else:
                    for var in scope.varList:
                        if not var['t'] or var['t'] and 'TYPE' not in var['t'].upper():
                            if var['i'] == 'IN':
                                arraysIn.append(var)
                            if var['i'] == 'INOUT':
                                arraysInOut.append(var)
                            if var['i'] == 'OUT':
                                arraysOut.append(var)
                # Check if there is any intent variables
                if len(arraysIn) + len(arraysInOut) + len(arraysOut) == 0:
                    continue

                # Add necessary module
                if not printsMode:
                    scope.addModuleVar([('MODE_MPPDB', None)])
                else:
                    scope.addModuleVar([('MODD_BLANK_n', ['LDUMMY1'])])

                # Prepare some FORTRAN comments
                commentIN = createElem('C', text='!Check all IN arrays', tail='\n')
                commentINOUT = createElem('C', text='!Check all INOUT arrays', tail='\n')
                commentOUT = createElem('C', text='!Check all OUT arrays', tail='\n')

                # 1) variables IN and INOUT block (beggining of the routine)
                if len(arraysIn) + len(arraysInOut) > 0:
                    if not printsMode:
                        ifMPPDBinit = createExpr("IF (MPPDB_INITIALIZED) THEN\n  END IF")[0]
                    else:
                        ifMPPDBinit = createExpr("IF (LDUMMY1) THEN\n  END IF")[0]
                    ifMPPDB = ifMPPDBinit.find('.//{*}if-block')

                    # Variables IN
                    if len(arraysIn) > 0:
                        ifMPPDB.insert(1, commentIN)
                        for i, var in enumerate(arraysIn):
                            if not printsMode:
                                ifMPPDB.insert(2 + i, addMPPDB_CHECK_statement(var, subRoutineName,
                                                                               strMSG='beg:'))
                            else:
                                ifMPPDB.insert(2 + i, addPrints_statement(var,
                                                                          typeofPrints='minmax'))
                                ifMPPDB.insert(3 + i, addPrints_statement(var,
                                                                          typeofPrints='shape'))

                    # Variables INOUT
                    if len(arraysInOut) > 0:
                        shiftLineNumber = 2 if len(arraysIn) > 0 else 1
                        if not printsMode:
                            ifMPPDB.insert(len(arraysIn) + shiftLineNumber, commentINOUT)
                        else:
                            ifMPPDB.insert(len(arraysIn)*2 + shiftLineNumber-1, commentINOUT)

                        for i, var in enumerate(arraysInOut):
                            if not printsMode:
                                ifMPPDB.insert(len(arraysIn) + shiftLineNumber + 1 + i,
                                               addMPPDB_CHECK_statement(var, subRoutineName,
                                                                        strMSG='beg:'))
                            else:
                                ifMPPDB.insert(len(arraysIn) + shiftLineNumber + 1 + i,
                                               addPrints_statement(var, typeofPrints='minmax'))

                    # Add the new IN and INOUT block
                    scope.insertStatement(scope.indent(ifMPPDBinit), first=True)

                # 2) variables INOUT and OUT block (end of the routine)
                if len(arraysInOut) + len(arraysOut) > 0:
                    if not printsMode:
                        ifMPPDBend = createExpr("IF (MPPDB_INITIALIZED) THEN\n  END IF")[0]
                    else:
                        ifMPPDBend = createExpr("IF (LDUMMY1) THEN\n  END IF")[0]
                    ifMPPDB = ifMPPDBend.find('.//{*}if-block')

                    # Variables INOUT
                    if len(arraysInOut) > 0:
                        ifMPPDB.insert(1, commentINOUT)
                        for i, var in enumerate(arraysInOut):
                            if not printsMode:
                                ifMPPDB.insert(2 + i, addMPPDB_CHECK_statement(var, subRoutineName,
                                                                               strMSG='end:'))
                            else:
                                ifMPPDB.insert(2 + i, addPrints_statement(var,
                                                                          typeofPrints='minmax'))

                    # Variables OUT
                    if len(arraysOut) > 0:
                        shiftLineNumber = 2 if len(arraysInOut) > 0 else 1
                        if not printsMode:
                            ifMPPDB.insert(len(arraysInOut) + shiftLineNumber, commentOUT)
                        else:
                            ifMPPDB.insert(len(arraysInOut)*2 + shiftLineNumber-1, commentOUT)
                        for i, var in enumerate(arraysOut):
                            if not printsMode:
                                ifMPPDB.insert(len(arraysInOut) + shiftLineNumber + 1 + i,
                                               addMPPDB_CHECK_statement(var, subRoutineName,
                                                                        strMSG='end:'))
                            else:
                                ifMPPDB.insert(len(arraysInOut) + shiftLineNumber + 1 + i,
                                               addPrints_statement(var, typeofPrints='minmax'))

                    # Add the new INOUT and OUT block
                    scope.insertStatement(scope.indent(ifMPPDBend), first=False)

    @debugDecor
    def addStack(self, model, stopScopes, wrapH=False):
        """
        Transform automatic arrays to stack-allocated arrays for GPU.

        Converts automatic (stack) arrays to explicit dynamic allocation
        using stack memory management for GPU execution.

        Parameters
        ----------
        model : str
            Target model: 'MESONH' or 'AROME'.
        stopScopes : list of str
            Scope paths where to stop recursion when adding stack arguments.
        wrapH : bool, optional
            Whether to wrap .h files.

        Notes
        -----
        - For AROME: Uses CRAY pointers and YLSTACK for memory management.
        - For MESONH: Uses POINTER and MNH_MEM_GET/MNH_MEM_RELEASE.
        - Only affects routines called from within stopScopes.
        """
        if model == 'AROME':
            # The AROME transformation needs an additional parameter
            # We apply the transformation only if the routine is called
            # from a scope within stopScopes
            for scope in [scope for scope in self.getScopes()
                          if scope.path in stopScopes or
                          self.tree.isUnderStopScopes(scope.path, stopScopes)]:
                # Intermediate transformation, needs cpp to be completed
                # This version would be OK if we didn't need to read again the files with fxtran
                # after transformation
                # nb = scope.modifyAutomaticArrays(
                #                            declTemplate="temp({type}, {name}, ({shape}))",
                #                            startTemplate="alloc({name})")

                # Full transformation, using CRAY pointers
                # In comparison with the original transformation of Philippe,
                # we do not call SOF with __FILE__ and __LINE__ because it breaks
                # future reading with fxtran
                nb = scope.modifyAutomaticArrays(
                         declTemplate="{type}, DIMENSION({shape}) :: {name}; " +
                                      "POINTER(IP_{name}_, {name})",
                         startTemplate="IP_{name}_=YLSTACK%L(KIND({name})/4);" +
                                       "YLSTACK%L(KIND({name})/4)=" +
                                       "YLSTACK%L(KIND({name})/4)+" +
                                       "KIND({name})*SIZE({name});" +
                                       "IF(YLSTACK%L(KIND({name})/4)>" +
                                       "YLSTACK%U(KIND({name})/4))" +
                                       "CALL SOF('" + scope.getFileName() + ":{name}', " +
                                       "KIND({name}))")

                if nb > 0:
                    # Some automatic arrays have been modified,
                    # we need to add an argument to the routine
                    scope.addArgInTree('YDSTACK', 'TYPE (STACK), INTENT(IN) :: YDSTACK', -1,
                                       stopScopes, moduleVarList=[('STACK_MOD', ['STACK'])],
                                       otherNames=['YLSTACK'],
                                       wrapH=wrapH)
                    # And we need the SOF subroutine
                    scope.addModuleVar([('STACK_MOD', 'SOF')])

                    # Copy the stack to a local variable and use it for call statements
                    # this operation must be done after the call to addArgInTree
                    scope.addVar([['YLSTACK', 'TYPE (STACK) :: YLSTACK', None]])
                    scope.insertStatement(createExpr('YLSTACK=YDSTACK')[0], True)
                    for argN in scope.findall('.//{*}call-stmt/{*}arg-spec/' +
                                              '{*}arg/{*}arg-N/../{*}named-E/{*}N'):
                        if n2name(argN) == 'YDSTACK':
                            argN[0].text = 'YLSTACK'

        elif model == 'MESONH':
            for scope in self.getScopes():
                # We apply the transformation only if the routine is called
                # from a scope within stopScopes
                if (not self.tree.isValid) or stopScopes is None or scope.path in stopScopes or \
                   self.tree.isUnderStopScopes(scope.path, stopScopes):
                    nb = scope.modifyAutomaticArrays(
                                declTemplate="{type}, DIMENSION({doubledotshape}), " +
                                             "POINTER, CONTIGUOUS :: {name}",
                                startTemplate="CALL MNH_MEM_GET({name}, {lowUpList})")
                    if nb > 0:
                        # Some automatic arrays have been modified
                        # we need to add the stack module,
                        scope.addModuleVar([('MODE_MNH_ZWORK',
                                             ['MNH_MEM_GET', 'MNH_MEM_POSITION_PIN',
                                              'MNH_MEM_RELEASE'])])
                        # to pin the memory position,
                        scope.insertStatement(
                            createExpr(f"CALL MNH_MEM_POSITION_PIN('{scope.path}')")[0], True)
                        # and to realease the memory
                        scope.insertStatement(
                            createExpr(f"CALL MNH_MEM_RELEASE('{scope.path}')")[0], False)
        else:
            raise PYFTError('Stack is implemented only for AROME and MESONH models')

    @debugDecor
    def inlineContainedSubroutinesPHYEX(self, simplify=False):
        """
        Inline all contained subroutines in the main subroutine
        Steps :
            - Identify contained subroutines
            - Look for all CALL statements, check if it is a containted routines; if yes, inline
            - Delete the containted routines
        :param simplify: try to simplify code (construct or variables becoming useless)
        :param loopVar: None to create new variable for each added DO loop
                        (around ELEMENTAL subroutine calls)
                        or a function that return the name of the variable to use for
                        the loop control. This function returns a string (name of the variable),
                        or True to create a new variable, or False to not transform this statement
                        The functions takes as arguments:
                          - lower and upper bounds as defined in the declaration statement
                          - lower and upper bounds as given in the statement
                          - name of the array
                          - index of the rank
        """
        return self.inlineContainedSubroutines(simplify=simplify, loopVar=_loopVarPHYEX)

    @debugDecor
    @updateVarList
    def removeIJDim(self, stopScopes, wrapH=False, simplify=False):
        """
        Transform routines to be called in a loop on columns
        :param stopScopes: scope paths where we stop to add the D argument (if needed)
        :param wrapH: see the PYFT class
        :param simplify: try to simplify code (remove useless dimensions in call)

        ComputeInSingleColumn :
        - Remove all Do loops on JI and JJ
        - Initialize former indexes JI, JJ, JIJ to first array element:
          JI=D%NIB, JJ=D%NJB, JIJ=D%NIJB
        - If simplify is True, replace (:,*) on I/J/IJ dimension on argument
          with explicit (:,*) on CALL statements:
            e.g. CALL FOO(D, A(:,JK,1), B(:,:))
                  ==> CALL FOO(D, A(JIJ,JK,1), B(:,:)) only if the target argument is not an array
        """

        indexToCheck = {'JI': ('D%NIB', 'D%NIT'),
                        'JJ': ('D%NJB', 'D%NJT'),
                        'JIJ': ('D%NIJB', 'D%NIJT')}
        hUupperBounds = [v[1] for v in indexToCheck.values()]  # Upper bounds for horizontal dim

        def slice2index(namedE, scope):
            """
            Transform a slice on the horizontal dimension into an index
            Eg.: X(1:D%NIJT, 1:D%NKT) => X(JIJ, 1:D%NKT) Be careful, this array is not contiguous.
                 X(1:D%NIJT, JK) => X(JIJ, JK)
            :param namedE: array to transform
            :param scope: scope where the array is
            """
            # Loop on all array dimensions
            for isub, sub in enumerate(namedE.findall('./{*}R-LT/{*}array-R/' +
                                                      '{*}section-subscript-LT/' +
                                                      '{*}section-subscript')):
                if ':' in alltext(sub):
                    loopIndex, _, _ = scope.findIndexArrayBounds(namedE, isub, _loopVarPHYEX)
                    if loopIndex in indexToCheck:  # To be transformed
                        if sub.text == ':':
                            sub.text = None
                            lowerBound = createElem('lower-bound')
                            sub.insert(0, lowerBound)
                        else:
                            lowerBound = sub.find('./{*}lower-bound')
                            lowerBound.tail = ''
                            for item in lowerBound:
                                lowerBound.remove(item)
                        upperBound = sub.find('./{*}upper-bound')
                        if upperBound is not None:
                            sub.remove(upperBound)
                        lowerBound.append(createExprPart(loopIndex))
                        if loopIndex not in indexRemoved:
                            indexRemoved.append(loopIndex)
            # Transform array-R/section-subscript-LT/section-subscript
            #      into parens-R>/element-LT/element if needed
            if ':' not in alltext(namedE.find('./{*}R-LT/{*}array-R/{*}section-subscript-LT')):
                namedE.find('./{*}R-LT/{*}array-R').tag = f'{{{NAMESPACE}}}parens-R'
                namedE.find('./{*}R-LT/{*}parens-R/' +
                            '{*}section-subscript-LT').tag = f'{{{NAMESPACE}}}element-LT'
                for ss in namedE.findall('./{*}R-LT/{*}parens-R/' +
                                         '{*}element-LT/{*}section-subscript'):
                    ss.tag = f'{{{NAMESPACE}}}element'
                    lowerBound = ss.find('./{*}lower-bound')
                    for item in lowerBound:
                        ss.append(item)
                    ss.remove(lowerBound)

        if simplify:
            self.attachArraySpecToEntity()

        # Loop on all scopes (reversed order); except functions (in particular
        # FWSED from ice4_sedimentation_stat)
        for scope in [scope for scope in self.getScopes()[::-1]
                      if 'func:' not in scope.path and
                         (scope.path in stopScopes or
                          self.tree.isUnderStopScopes(scope.path, stopScopes,
                                                      includeInterfaces=True))]:
            # 0 - Preparation
            scope.addArrayParentheses()
            scope.expandAllArraysPHYEX()

            indexRemoved = []

            # 1 - Remove all DO loops on JI and JJ for preparation to compute on KLEV only
            # Look for all do-nodes, check if the loop-index is one of the authorized
            # list (indexToCheck), if found, removes it
            for doNode in scope.findall('.//{*}do-construct')[::-1]:
                for loopI in doNode.findall('./{*}do-stmt/{*}do-V/{*}named-E/{*}N'):
                    loopIname = n2name(loopI).upper()
                    if loopIname in indexToCheck:
                        # Move the content of the doNode (except do-stmt and end_do_stmt)
                        # in parent node
                        par = scope.getParent(doNode)
                        index = list(par).index(doNode)
                        for item in doNode[1:-1][::-1]:
                            par.insert(index, item)
                        par.remove(doNode)  # remove the do_construct
                        if loopIname not in indexRemoved:
                            indexRemoved.append(loopIname)

            # 2 - Reduce horizontal dimensions for intrinsic array functions
            # SUM(X(:,:)) => SUM(X(JI, X))
            # In the simplify==True case, SUM(X(:,:)) becomes SUM(X(:)) by removing first dimension
            for intr in scope.findall('.//{*}R-LT/{*}parens-R/../..'):
                intrName = n2name(intr.find('./{*}N')).upper()
                if intrName in ('PACK', 'UNPACK', 'COUNT', 'MAXVAL', 'MINVAL', 'ALL', 'ANY', 'SUM'):
                    # Is it part of an expression or of an affectation statement?
                    # eg: CALL(UNPACK(Y(:), MASK=G(:,:)) * Z(:))
                    # or  X(:,:) = UNPACK(Y(:), MASK=G(:,:)) * Z(:)
                    # If yes, we also need to transform X and Z
                    # if not, only arrays inside the function are transformed
                    parToUse = intr
                    par = intr
                    while par is not None and not isStmt(par):
                        par = scope.getParent(par)
                        if tag(par) in ('a-stmt', 'op-E'):
                            parToUse = par

                    # 2.1 Loop on all arrays in the expression using this intrinsic function
                    #     to replace horizontal dimensions by indexes
                    for namedE in parToUse.findall('.//{*}R-LT/{*}array-R/../..'):
                        slice2index(namedE, scope)

                    # 2.2 Replace intrinsic function when argument becomes a scalar
                    if intr.find('.//{*}R-LT/{*}array-R') is None:
                        if intrName in ('MAXVAL', 'MINVAL', 'SUM', 'ALL', 'ANY'):
                            # eg: MAXVAL(X(:)) => MAXVAL(X(JI)) => X(JI)
                            parens = intr.find('./{*}R-LT/{*}parens-R')
                            parens.tag = f'{{{NAMESPACE}}}parens-E'
                            intrPar = scope.getParent(intr)
                            intrPar.insert(list(intrPar).index(intr), parens)
                            intrPar.remove(intr)
                        elif intrName == 'COUNT':
                            # eg: COUNT(X(:)) => COUNT(X(JI)) => MERGE(1, 0., X(JI))
                            nodeN = intr.find('./{*}N')
                            for item in nodeN[1:]:
                                nodeN.remove(item)
                            nodeN.find('./{*}n').text = 'MERGE'
                            elementLT = intr.find('./{*}R-LT/{*}parens-R/{*}element-LT')
                            for val in (1, 0):
                                element = createElem('element', tail=', ')
                                element.append(createExprPart(val))
                                elementLT.insert(0, element)

            if simplify:
                # 3 - Remove useless dimensions
                # Arrays only on horizontal dimensions are transformed into scalars
                #  - at declaration "REAL :: P(D%NIT)" => "REAL :: P"
                #  - during call "CALL FOO(P(:)" => "CALL FOO(P)"
                #                "CALL FOO(Z(:,IK)" => "CALL FOO(Z(JIJ,IK)"
                #  - but "CALL FOO(Z(:,:)" is kept untouched
                # All arrays are transformed except IN/OUT arrays of the top subroutine (stopScopes)
                # that cannot be transformed into scalar

                # At least for rain_ice.F90, inlining must be performed before executing this code
                assert scope.find('.//{*}include') is None and \
                       scope.find('.//{*}include-stmt') is None, \
                       "inlining must be performed before removing horizontal dimensions"

                if scope.path in stopScopes:
                    # List of dummy arguments whose shape cannot be modified
                    preserveShape = [v['n'] for v in scope.varList if v['arg']]
                else:
                    preserveShape = []

                # 4 - For all subroutines or modi_ interface
                if 'sub:' in scope.path:
                    # Remove suppressed dimensions "Z(JIJI)" => "Z"
                    # We cannot do this based upon declaration transformation because an array can
                    # be declared in one scope and used in another sub-scope
                    for namedE in scope.findall('.//{*}named-E/{*}R-LT/{*}parens-R/../..'):
                        if n2name(namedE.find('./{*}N')).upper() not in preserveShape:
                            var = scope.varList.findVar(n2name(namedE.find('./{*}N')).upper())
                            if var is not None and var['as'] is not None and len(var['as']) > 0:
                                subs = namedE.findall('./{*}R-LT/{*}parens-R/' +
                                                      '{*}element-LT/{*}element')
                                if (len(subs) == 1 and var['as'][0][1] in hUupperBounds) or \
                                   (len(subs) == 2 and (var['as'][0][1] in hUupperBounds and
                                                        var['as'][1][1] in hUupperBounds)):
                                    namedE.remove(namedE.find('./{*}R-LT'))

                    # Remove (:) or (:,:) for horizontal array in call-statement
                    # or replace ':' by index
                    for call in scope.findall('.//{*}call-stmt'):
                        for namedE in call.findall('./{*}arg-spec//{*}named-E'):
                            subs = namedE.findall('.//{*}section-subscript')
                            var = scope.varList.findVar(n2name(namedE.find('./{*}N')).upper())
                            if len(subs) > 0 and (var is None or var['as'] is None or
                                                  len(var['as']) < len(subs)):
                                # Before adding a warning, functions (especially unpack) must
                                # be recognised
                                # logging.warning(("Don't know if first dimension of {name} must " +
                                #                 "be modified or not -> kept untouched"
                                #                ).format(name=alltext(namedE)))
                                remove = False  # to remove completly the parentheses
                                index = False  # to transform ':' into index
                            elif (len(subs) >= 2 and
                                  ':' in alltext(subs[0]) and var['as'][0][1] in hUupperBounds and
                                  ':' in alltext(subs[1]) and var['as'][1][1] in hUupperBounds):
                                # eg: CALL(P(:, :)) with SIZE(P, 1) == D%NIT and SIZE(P, 2) == D%NJT
                                remove = len(subs) == 2
                                index = (len(subs) > 2 and
                                         len([sub for sub in subs if ':' in alltext(sub)]) == 2)
                            elif (len(subs) >= 1 and
                                  ':' in alltext(subs[0]) and var['as'][0][1] in hUupperBounds):
                                # eg: CALL(P(:)) with SIZE(P, 1) == D%NJT
                                remove = len(subs) == 1
                                index = (len(subs) > 1 and
                                         len([sub for sub in subs if ':' in alltext(sub)]) == 1)
                            else:
                                remove = False
                                index = False
                            if remove:
                                if n2name(namedE.find('./{*}N')).upper() in preserveShape:
                                    slice2index(namedE, scope)
                                else:
                                    nodeRLT = namedE.find('.//{*}R-LT')
                                    scope.getParent(nodeRLT).remove(nodeRLT)
                            if index:
                                slice2index(namedE, scope)

                            # Remove useless ':'
                            subs = namedE.findall('.//{*}section-subscript')  # After transform
                            if len(subs) > 0 and all(alltext(sub) == ':' for sub in subs):
                                nodeRLT = namedE.find('.//{*}R-LT')
                                scope.getParent(nodeRLT).remove(nodeRLT)

                    # Remove dimensions in variable declaration statements
                    # This modification must be done after other modifications so that
                    # the findVar method still return an array
                    for decl in scope.findall('.//{*}T-decl-stmt/{*}EN-decl-LT/{*}EN-decl'):
                        name = n2name(decl.find('./{*}EN-N/{*}N')).upper()
                        if name not in preserveShape:
                            varsShape = decl.findall('.//{*}shape-spec-LT')
                            for varShape in varsShape:
                                subs = varShape.findall('.//{*}shape-spec')
                                if (len(subs) == 1 and alltext(subs[0]) in hUupperBounds) or \
                                   (len(subs) == 2 and (alltext(subs[0]) in hUupperBounds and
                                                        alltext(subs[1]) in hUupperBounds)):
                                    # Transform array declaration into scalar declaration
                                    itemToRemove = scope.getParent(varShape)
                                    scope.getParent(itemToRemove).remove(itemToRemove)
                                    # We should set scope.varList to None here to clear the cache
                                    # but we don't to save some computational time

            # 4 - Values for removed indexes
            for loopIndex in indexRemoved:
                # Initialize former indexes JI,JJ,JIJ to first array element:
                # JI=D%NIB, JJ=D%NJB, JIJ=D%NIJB
                scope.insertStatement(
                    createExpr(loopIndex + " = " + indexToCheck[loopIndex][0])[0], True)
            if len(indexRemoved) > 0:
                scope.addArgInTree('D', 'TYPE(DIMPHYEX_t), INTENT(IN) :: D',
                                   0, stopScopes, moduleVarList=[('MODD_DIMPHYEX', ['DIMPHYEX_t'])],
                                   wrapH=wrapH)
            # Check loop index presence at declaration of the scope
            scope.addVar([[loopIndex, 'INTEGER :: ' + loopIndex, None]
                          for loopIndex in indexRemoved
                          if scope.varList.findVar(loopIndex, exactScope=True) is None])

    def _mnh_expand_var(self):
        """
        :return: the list the variables needed by the mnh_expand directives
        """

        result = []
        # Look for variables needed for the mnh_expand directives
        for node in self.findall('.//{*}C'):
            if node.text.startswith('!$mnh_expand_array') or \
               node.text.startswith('!$mnh_expand_where'):
                elems = node.text.split('(')[1].split(')')[0].split(',')
                result.extend([v.strip().upper() for v in [e.split('=')[0] for e in elems]])
        return result

    @debugDecor
    def removePHYEXUnusedLocalVar(self, excludeList=None, simplify=False):
        """
        Remove unused local variables (dummy and module variables are not suppressed)
        This function is identical to variables.removeUnusedLocalVar except that this one
        is specific to the PHYEX code and take into account the mnh_expand directives.
        :param excludeList: list of variable names to exclude from removal (even if unused)
        :param simplify: try to simplify code (if we delete a declaration statement that used a
                         variable as kind selector, and if this variable is not used else where,
                         we also delete it)
        """

        if excludeList is None:
            excludeList = []
        return self.removeUnusedLocalVar(excludeList=excludeList + self._mnh_expand_var(),
                                         simplify=simplify)

    @debugDecor
    def checkPHYEXUnusedLocalVar(self,  mustRaise=False, excludeList=None):
        """
        :param mustRaise: True to raise
        :param excludeList: list of variable names to exclude from the check
        Issue a logging.warning if there are unused local variables
        If mustRaise is True, issue a logging.error instead and raise an error
        """

        if excludeList is None:
            excludeList = []
        return self.checkUnusedLocalVar(mustRaise=mustRaise,
                                        excludeList=excludeList + self._mnh_expand_var())

    @debugDecor
    def expandAllArraysPHYEX(self, concurrent=False):
        """
        Transform array syntax into DO loops
        :param concurrent: use 'DO CONCURRENT' instead of simple 'DO' loops
        """

        # For simplicity, all functions (not only array functions) have been searched
        # in the PHYEX source code
        funcList = ['AA2', 'AA2W', 'AF3', 'AM3', 'ARTH', 'BB3', 'BB3W', 'COEFJ', 'COLL_EFFI',
                    'DELTA', 'DELTA_VEC', 'DESDTI', 'DESDTW', 'DQSATI_O_DT_1D',
                    'DQSATI_O_DT_2D_MASK', 'DQSATI_O_DT_3D', 'DQSATW_O_DT_1D',
                    'DQSATW_O_DT_2D_MASK', 'DQSATW_O_DT_3D', 'DSDD', 'DXF', 'DXM', 'DYF',
                    'DYM', 'DZF', 'DZM', 'ESATI', 'ESATW', 'FUNCSMAX', 'GAMMA_INC', 'GAMMA_X0D',
                    'GAMMA_X1D', 'GENERAL_GAMMA', 'GET_XKER_GWETH', 'GET_XKER_N_GWETH',
                    'GET_XKER_N_RACCS', 'GET_XKER_N_RACCSS', 'GET_XKER_N_RDRYG',
                    'GET_XKER_N_SACCRG', 'GET_XKER_N_SDRYG', 'GET_XKER_N_SWETH', 'GET_XKER_RACCS',
                    'GET_XKER_RACCSS', 'GET_XKER_RDRYG', 'GET_XKER_SACCRG', 'GET_XKER_SDRYG',
                    'GET_XKER_SWETH', 'GX_M_M', 'GX_M_U', 'GX_U_M', 'GX_V_UV', 'GX_W_UW', 'GY_M_M',
                    'GY_M_V', 'GY_U_UV', 'GY_V_M', 'GY_W_VW', 'GZ_M_M', 'GZ_M_W', 'GZ_U_UW',
                    'GZ_V_VW', 'GZ_W_M', 'HYPGEO', 'ICENUMBER2', 'LEAST_LL', 'LNORTH_LL',
                    'LSOUTH_LL', 'LWEST_LL', 'MOMG', 'MXF', 'MXM', 'MYF', 'MYM', 'MZF', 'MZM',
                    'QSATI_0D', 'QSATI_1D', 'QSATI_2D', 'QSATI_2D_MASK', 'QSATI_3D',
                    'QSATMX_TAB', 'QSATW_0D', 'QSATW_1D', 'QSATW_2D', 'QSATW_2D_MASK',
                    'QSATW_3D', 'RECT', 'REDIN', 'SINGL_FUNCSMAX', 'SM_FOES_0D', 'SM_FOES_1D',
                    'SM_FOES_2D', 'SM_FOES_2D_MASK', 'SM_FOES_3D', 'SM_PMR_HU_1D', 'SM_PMR_HU_3D',
                    'TIWMX_TAB', 'TO_UPPER', 'ZRIDDR', 'GAMMLN', 'COUNTJV2D', 'COUNTJV3D', 'UPCASE']

        return self.removeArraySyntax(concurrent=concurrent, useMnhExpand=False,
                                      loopVar=_loopVarPHYEX, reuseLoop=False,
                                      funcList=funcList, updateMemSet=True, updateCopy=True)

    @debugDecor
    def mathFunctoBRFunc(self):
        """
        Convert intrinsic math functions **, LOG, ATAN, **2, **3, **4, EXP, COS, SIN, ATAN2
        into a self defined function BR_ for MesoNH CPU/GPU bit-reproductibility
        """
        # Power integer allowed for BR_Pn and functions converted (from modi_bitrep.f90)
        powerBRList = [2, 3, 4]
        mathBRList = ['ALOG', 'LOG', 'EXP', 'COS', 'SIN', 'ASIN', 'ATAN', 'ATAN2']

        for scope in self.getScopes():
            # 1/2 Look for all operations and seek for power **
            # <f:op-E>
            #  ... ==> leftOfPow
            #  <f:op>
            #    <f:o>**</f:o>
            #  </f:op>
            #  ... ==> rightOfPow
            # </f:op-E>
            for opo in scope.findall('.//{*}o'):
                if alltext(opo) == '**':
                    op = scope.getParent(opo)
                    opE = scope.getParent(opo, level=2)
                    parOfopE = scope.getParent(opo, level=3)
                    # Save the position of the opE that will be converted
                    index = list(parOfopE).index(opE)

                    # Get the next/previous object after/before the ** operator which are
                    # the siblings of the parent of <f:o>*</f:o>
                    rightOfPow = scope.getSiblings(op, after=True, before=False)[0]
                    leftOfPow = scope.getSiblings(op, after=False, before=True)[0]

                    # Prepare the object that will contain the left and right of Pow
                    nodeRLT = createElem('R-LT')
                    parensR = createElem('parens-R', text='(', tail=')')
                    elementLT = createElem('element-LT')

                    # Regarding the right part of pow(), build a new node expression :
                    #  If it is a number and check only for 2, 3 and 4 (e.g. A**2, B**3, D**4 etc)
                    #  The literal value is used (not its digits): '2', '2.', '2.0', '2._JPRB'
                    #  give BR_P2 whereas '0.2', '0.02' or '0.3E0' give BR_POW
                    powerNumber = None
                    if tag(rightOfPow) == 'literal-E':
                        powerNumber = _literalIntegerPower(alltext(rightOfPow), powerBRList)
                        if powerNumber is not None:
                            # <f:named-E>
                            #   <f:N>
                            #     <f:n>BR_Pn</f:n>
                            #   </f:N>
                            #   <f:R-LT>
                            #     <f:parens-R>(
                            #       <f:element-LT>
                            #       <f:element>
                            #   	... ==> leftOfPow
                            #       </f:element>,
                            #       </f:element-LT>
                            #     </f:parens-R>)
                            #   </f:R-LT>
                            # </f:named-E>
                            nodeBRP = createExprPart('BR_P' + str(powerNumber))
                            element = createElem('element')
                            element.append(leftOfPow)
                            elementLT.append(element)
                    # If the right part of pow() is not a number OR it is a number
                    # except 2, 3 or 4 (powerBRList)
                    if powerNumber is None:
                        # <f:named-E>
                        #   <f:N>
                        #     <f:n>BR_POW</f:n>   or <f:n>BR_Pn</f:n>
                        #   </f:N>
                        #   <f:R-LT>
                        #     <f:parens-R>(
                        #       <f:element-LT>
                        #       <f:element>
                        #   	... ==> leftOfPow
                        #       </f:element>,
                        #         <f:element>
                        #   	  ... ==> rightOfPow
                        #        </f:element>
                        #       </f:element-LT>
                        #     </f:parens-R>)
                        #   </f:R-LT>
                        # </f:named-E>
                        nodeBRP = createExprPart('BR_POW')
                        leftElement = createElem('element', tail=',')
                        leftElement.append(leftOfPow)
                        rightElement = createElem('element')
                        rightElement.append(rightOfPow)
                        elementLT.append(leftElement)
                        elementLT.append(rightElement)

                    # Insert the RLT object as a sibling of the BR_ object,
                    # e.g. instead of the old object
                    parensR.append(elementLT)
                    nodeRLT.append(parensR)
                    nodeBRP.insert(1, nodeRLT)
                    nodeBRP.tail = opE.tail
                    parOfopE.remove(opE)
                    parOfopE.insert(index, nodeBRP)

                    # Add necessary module in the current scope
                    scope.addModuleVar([('MODI_BITREP', None)])

            # 2/2 Look for all specific functions LOG, ATAN, EXP,etc
            for nnn in scope.findall('.//{*}named-E/{*}N/{*}n'):
                if alltext(nnn).upper() in mathBRList:
                    if alltext(nnn).upper() == 'ALOG':
                        nnn.text = 'BR_LOG'
                    else:
                        nnn.text = 'BR_' + nnn.text
                    # Add necessary module in the current scope
                    scope.addModuleVar([('MODI_BITREP', None)])

    @debugDecor
    @updateVarList
    def shumanFUNCtoCALL(self, useDevice=True):
        """
        Convert all calling of functions and gradient present in shumansGradients
        table into the use of subroutines
        and use mnh_expand_directives to handle intermediate computations
        """
        def getDimsAndMNHExpandIndexes(zshugradwkDim, dimWorkingVar=''):
            dimSuffRoutine = ''
            if zshugradwkDim == 1:
                dimSuffRoutine = '2D'  # e.g. in turb_ver_dyn_flux : MZM(ZCOEFS(:,IKB))
                dimSuffVar = '1D'
                mnhExpandArrayIndexes = 'JIJ=IIJB:IIJE'
                localVariables = ['JIJ']
            elif zshugradwkDim == 2:
                dimSuffVar = '2D'
                if 'D%NKT' in dimWorkingVar:
                    mnhExpandArrayIndexes = 'JIJ=IIJB:IIJE,JK=1:IKT'
                    localVariables = ['JIJ', 'JK']
                elif 'D%NIT' in dimWorkingVar and 'D%NJT' in dimWorkingVar:
                    # only found in turb_hor*
                    mnhExpandArrayIndexes = 'JI=1:IIT,JJ=1:IJT'
                    localVariables = ['JI', 'JJ']
                    dimSuffRoutine = '2D'  # e.g. in turb_hor : MZM(PRHODJ(:,:,IKB))
                else:
                    # raise PYFTError('mnhExpandArrayIndexes construction case ' +
                    #                 'is not handled, case for zshugradwkDim == 2, ' +
                    #                 "dimWorkingVar = ' + dimWorkingVar)
                    dimSuffRoutine = ''
                    mnhExpandArrayIndexes = 'JIJ=IIJB:IIJE,JK=1:IKT'
                    localVariables = ['JIJ', 'JK']
            elif zshugradwkDim == 3:  # case for turb_hor 3D variables
                dimSuffVar = '3D'
                mnhExpandArrayIndexes = 'JI=1:IIT,JJ=1:IJT,JK=1:IKT'
                localVariables = ['JI', 'JJ', 'JK']
            else:
                raise PYFTError('Shuman func to routine conversion not implemented ' +
                                'for 4D+ dimensions variables')
            return dimSuffRoutine, dimSuffVar, mnhExpandArrayIndexes, localVariables

        def FUNCtoROUTINE(scope, stmt, itemFuncN, localShumansCount, inComputeStmt,
                          nbzshugradwk, zshugradwkDim, dimWorkingVar):
            """
            :param scope: node on which the calling function is present before transformation
            :param stmt: statement node (a-stmt or call-stmt) that contains the function(s) to be
                         transformed
            :param itemFuncN: <n>FUNCTIONNAME</n> node
            :param localShumansCount: instance of the shumansGradients dictionnary
                                      for the given scope (which contains the number of times a
                                      function has been called within a transformation)
            :param dimWorkingVar: string of the declaration of a potential working variable
                                  depending on the array on wich the shuman is applied
                                  (e.g. MZM(PRHODJ(:,IKB));
                                        dimWorkingVar = 'REAL, DIMENSION(D%NIJT) :: ' )
            :return zshugradwk
            :return callStmt: the new CALL to the routines statement
            :return computeStmt: the a-stmt computation statement if there was an operation
                                 in the calling function in stmt
            :return localVariables: list of local variables needed for the mnh_expand directive
            """
            localVariables = []
            # Function name, parent and grandParent
            parStmt = scope.getParent(stmt)
            parItemFuncN = scope.getParent(itemFuncN)  # <N><n>MZM</N></n>
            # <named-E><N><n>MZM</N></n> <R-LT><f:parens-R>(<f:element-LT><f:element>....
            grandparItemFuncN = scope.getParent(itemFuncN, level=2)
            funcName = alltext(itemFuncN)

            # workingItem = Content of the function
            indexForCall = list(parStmt).index(stmt)
            if inComputeStmt:
                # one for !$mnh_expand, one for !$acc kernels added at the previous
                # call to FUNCtoROUTINE
                indexForCall -= 2
            siblsItemFuncN = scope.getSiblings(parItemFuncN, after=True, before=False)
            workingItem = siblsItemFuncN[0][0][0]
            # Case where & is present in the working item.
            # We must look for all contents until the last ')'
            if len(siblsItemFuncN[0][0]) > 1:
                # last [0] is to avoid getting the '( )' from the function
                workingItem = scope.updateContinuation(siblsItemFuncN[0][0], removeALL=True,
                                                       align=False, addBegin=False)[0]

            # Detect if the workingItem contains expressions, if so:
            # create a compute statement embedded by mnh_expand directives
            opE = workingItem.findall('.//{*}op-E')
            scope.removeArrayParenthesesInNode(workingItem)
            computeStmt, remaningArgsofFunc = [], ''
            dimSuffVar = str(zshugradwkDim) + 'D'
            dimSuffRoutine, dimSuffVar, mnhExpandArrayIndexes, _ = \
                getDimsAndMNHExpandIndexes(zshugradwkDim, dimWorkingVar)
            if len(opE) > 0:
                nbzshugradwk += 1
                computingVarName = 'ZSHUGRADWK'+str(nbzshugradwk)+'_'+str(zshugradwkDim)+'D'
                # Add the declaration of the new computing var and workingVar if not already present
                if not scope.varList.findVar(computingVarName):
                    scope.addVar([[computingVarName, dimWorkingVar + computingVarName, None]])
                else:
                    # Case of nested shuman/gradients with a working variable already declared.
                    # dimWorkingVar is only set again for mnhExpandArrayIndexes
                    computeVar = scope.varList.findVar(computingVarName)
                    dimWorkingVar = 'REAL, DIMENSION('
                    for dims in computeVar['as'][:arrayDim]:
                        dimWorkingVar += dims[1] + ','
                    dimWorkingVar = dimWorkingVar[:-1] + ') ::'

                dimSuffRoutine, dimSuffVar, mnhExpandArrayIndexes, localVariables = \
                    getDimsAndMNHExpandIndexes(zshugradwkDim, dimWorkingVar)

                # Insert the directives and the compute statement
                mnhOpenDir = "!$mnh_expand_array(" + mnhExpandArrayIndexes + ")"
                mnhCloseDir = "!$mnh_end_expand_array(" + mnhExpandArrayIndexes + ")"
                # workingItem[0] is to avoid getting elements unnecessary in gradient calls
                # such as , PDZZ in GZ_U_UW(PIMPL*ZRES + PEXPL*PUM, PDZZ)
                workingComputeItem = workingItem[0]
                # Only the first argument is saved; multiple arguments is not handled
                if len(workingItem) == 2:
                    remaningArgsofFunc = ',' + alltext(workingItem[1])
                elif len(workingItem) > 2:
                    raise PYFTError('ShumanFUNCtoCALL: expected maximum 1 argument in shuman ' +
                                    'function to transform')
                computeStmt = createExpr(computingVarName + " = " + alltext(workingComputeItem))[0]
                workingItem = computeStmt.find('.//{*}E-1')

                parStmt.insert(indexForCall, createElem('C', text='!$acc kernels', tail='\n'))
                parStmt.insert(indexForCall + 1, createElem('C', text=mnhOpenDir, tail='\n'))
                parStmt.insert(indexForCall + 2, computeStmt)
                parStmt.insert(indexForCall + 3, createElem('C', text=mnhCloseDir, tail='\n'))
                parStmt.insert(indexForCall + 4, createElem('C',
                               text='!$acc end kernels', tail='\n'))
                parStmt.insert(indexForCall + 5, createElem('C',
                               text='!', tail='\n'))  # To increase readibility
                indexForCall += 6

            # Add the new CALL statement
            if zshugradwkDim == 1:
                dimSuffRoutine = '2D'
            workingVar = 'Z' + funcName + dimSuffVar + '_WORK' + str(localShumansCount[funcName])
            if useDevice and funcName in ('GY_U_UV', 'GX_V_UV'):
                gpuGradientImplementation = '_DEVICE('
                newFuncName = funcName + dimSuffRoutine + '_DEVICE'
            elif dimSuffRoutine == '2D' and funcName.endswith('2D'):
                gpuGradientImplementation = '_PHY(D, '
                newFuncName = funcName + '_PHY'
            else:
                gpuGradientImplementation = '_PHY(D, '
                newFuncName = funcName + dimSuffRoutine + '_PHY'
            callStmt = createExpr("CALL " + funcName + dimSuffRoutine + gpuGradientImplementation
                                  + alltext(workingItem) + remaningArgsofFunc +
                                  ", " + workingVar + ")")[0]
            parStmt.insert(indexForCall, callStmt)

            # Remove the function/gradient from the original statement
            parOfgrandparItemFuncN = scope.getParent(grandparItemFuncN)
            indexWorkingVar = list(parOfgrandparItemFuncN).index(grandparItemFuncN)
            savedTail = grandparItemFuncN.tail
            parOfgrandparItemFuncN.remove(grandparItemFuncN)

            # Add the working variable within the original statement
            xmlWorkingvar = createExprPart(workingVar)
            xmlWorkingvar.tail = savedTail
            parOfgrandparItemFuncN.insert(indexWorkingVar, xmlWorkingvar)

            # Add the declaration of the shuman-gradient workingVar if not already present
            if not scope.varList.findVar(workingVar):
                scope.addVar([[workingVar, dimWorkingVar + workingVar, None]])

            return (callStmt, computeStmt, nbzshugradwk, newFuncName,
                    localVariables, mnhExpandArrayIndexes)

        shumansGradients = {'MZM': 0, 'MXM': 0, 'MYM': 0, 'MZF': 0, 'MXF': 0, 'MYF': 0,
                            'DZM': 0, 'DXM': 0, 'DYM': 0, 'DZF': 0, 'DXF': 0, 'DYF': 0,
                            'MXM2D': 0, 'MYM2D': 0, 'MXF2D': 0, 'MYF2D': 0,
                            'DXM2D': 0, 'DYM2D': 0, 'DXF2D': 0, 'DYF2D': 0,
                            'GZ_M_W': 0, 'GZ_W_M': 0, 'GZ_U_UW': 0, 'GZ_V_VW': 0,
                            'GX_M_U': 0, 'GX_U_M': 0, 'GX_W_UW': 0, 'GX_M_M': 0,
                            'GY_V_M': 0, 'GY_M_V': 0, 'GY_W_VW': 0, 'GY_M_M': 0,
                            'GX_V_UV': 0, 'GY_U_UV': 0}
        scopes = self.getScopes()
        if len(scopes) == 0 or scopes[0].path.split('/')[-1].split(':')[1][:4] == 'MODD':
            return
        for scope in scopes:
            if 'sub:' in scope.path and 'func' not in scope.path \
               and 'interface' not in scope.path:
                # Init : look for all a-stmt and call-stmt which contains a shuman or
                # gradients function, and save it into a list foundStmtandCalls
                localVariablesToAdd = set()
                foundStmtandCalls, computeStmtforParenthesis = {}, []
                aStmt = scope.findall('.//{*}a-stmt')
                callStmts = scope.findall('.//{*}call-stmt')
                aStmtandCallStmts = aStmt + callStmts
                funcToSuppress = set()
                for stmt in aStmtandCallStmts:
                    elemN = stmt.findall('.//{*}n')
                    for el in elemN:
                        if alltext(el) in list(shumansGradients):
                            funcToSuppress.add(alltext(el))
                            # Expand the single-line if-stmt necessary
                            # to add all the new lines further.
                            parStmt = scope.getParent(stmt)
                            if tag(parStmt) == 'action-stmt':
                                scope.changeIfStatementsInIfConstructs(
                                    singleItem=scope.getParent(parStmt))

                            if str(stmt) in foundStmtandCalls:
                                foundStmtandCalls[str(stmt)][1] += 1
                            else:
                                foundStmtandCalls[str(stmt)] = [stmt, 1]

                # For each a-stmt and call-stmt containing at least 1 shuman/gradient function
                subToInclude = set()
                for stmt in foundStmtandCalls:
                    localShumansGradients = copy.deepcopy(shumansGradients)
                    elemToLookFor = [foundStmtandCalls[stmt][0]]
                    previousComputeStmt = []
                    maxnbZshugradwk = 0

                    while len(elemToLookFor) > 0:
                        nbzshugradwk = 0
                        for elem in elemToLookFor:
                            elemN = elem.findall('.//{*}n')
                            for el in elemN:
                                if alltext(el) in list(localShumansGradients.keys()):
                                    # Check the dimensions of the stmt objects in which the
                                    # function exist for handling selecting-index
                                    # shuman-function use
                                    # 1) if the stmt is from an a-astmt, check E1
                                    nodeE1var = foundStmtandCalls[stmt][0].findall(
                                                './/{*}E-1/{*}named-E/{*}N')
                                    if len(nodeE1var) > 0:
                                        var = scope.varList.findVar(alltext(nodeE1var[0]))
                                        allSubscripts = foundStmtandCalls[stmt][0].findall(
                                                            './/{*}E-1//{*}named-E/{*}R-LT/' +
                                                            '{*}array-R/{*}section-subscript-LT')
                                    # 2) if the stmt is from a call-stmt,
                                    #    check the first <named-E><N> in the function
                                    else:
                                        elPar = scope.getParent(el, level=2)  # MXM(...)
                                        callVar = elPar.findall('.//{*}named-E/{*}N')
                                        if alltext(el)[0] == 'G':
                                            # If it is a gradient, the array on which the gradient
                                            # is applied is the last argument

                                            # callVar[-1] is array on which the gradient is applied
                                            var = scope.varList.findVar(alltext(callVar[-1]))
                                            shumanIsCalledOn = scope.getParent(callVar[-1])
                                        else:
                                            # Shumans
                                            var, inested = None, 0
                                            # pylint: disable-next=unsubscriptable-object
                                            while (not var or var['as'] is None or
                                                   len(var['as']) == 0):
                                                # While the var is not an array already declared
                                                # callVar[0] is the first array on which the
                                                # function is applied
                                                var = scope.varList.findVar(
                                                           alltext(callVar[inested]))
                                                inested += 1
                                            shumanIsCalledOn = scope.getParent(callVar[inested-1])
                                        allSubscripts = shumanIsCalledOn.findall(
                                                            './/{*}R-LT/{*}array-R/' +
                                                            '{*}section-subscript-LT')

                                    # if var: # Protection in case of nested functions,
                                    # var is not an array but None
                                    arrayDim = len(var['as'])

                                    # Look for subscripts in case of array sub-selection
                                    # (such as 1 or IKB)
                                    if len(allSubscripts) > 0:
                                        for subLT in allSubscripts:
                                            for sub in subLT:
                                                lowerBound = sub.findall('.//{*}lower-bound')
                                                if len(lowerBound) > 0:
                                                    if len(sub.findall('.//{*}upper-bound')) > 0:
                                                        # For protection: not handled with
                                                        #                 lower:upper bounds
                                                        raise PYFTError('ShumanFUNCtoCALL does ' +
                                                                        'not handle conversion ' +
                                                                        'to routine of array ' +
                                                                        'subselection lower:upper' +
                                                                        ': how to set up the ' +
                                                                        'shape of intermediate ' +
                                                                        'arrays ?')
                                                    # Handle change of dimensions for
                                                    # selecting index for the working arrays
                                                    arrayDim -= 1

                                    # Build the dimensions declaration in case of
                                    # working/intermediate variable needed
                                    dimWorkingVar = ''
                                    if var:
                                        dimWorkingVar = 'REAL, DIMENSION('
                                        for dims in var['as'][:arrayDim]:
                                            dimWorkingVar += dims[1] + ','
                                        dimWorkingVar = dimWorkingVar[:-1] + ') ::'

                                    # Add existing working variable with the name of the function
                                    localShumansGradients[alltext(el)] += 1

                                    # To be sure that ending !comments after the statement is
                                    # not impacting the placement of the last !mnh_expand_array
                                    if foundStmtandCalls[stmt][0].tail:
                                        foundStmtandCalls[stmt][0].tail = \
                                            foundStmtandCalls[stmt][0].tail.replace('\n', '') + '\n'
                                    else:
                                        foundStmtandCalls[stmt][0].tail = '\n'

                                    # Transform the function into a call statement
                                    result = FUNCtoROUTINE(scope, elem, el,
                                                           localShumansGradients,
                                                           elem in previousComputeStmt,
                                                           nbzshugradwk, arrayDim,
                                                           dimWorkingVar)
                                    (newCallStmt, newComputeStmt,
                                     nbzshugradwk, newFuncName, lv,
                                     mnhExpandArrayIndexes) = result
                                    localVariablesToAdd.update(lv)
                                    subToInclude.add(newFuncName)
                                    # Update the list of elements to check if there are still
                                    # remaining function to convert within the new call-stmt
                                    elemToLookFor.append(newCallStmt)

                                    # If a new intermediate compute statement was created, it needs
                                    # to be checked and add Parenthesis to arrays for mnh_expand
                                    if len(newComputeStmt) > 0:
                                        elemToLookFor.append(newComputeStmt)
                                        computeStmtforParenthesis.append(
                                            [newComputeStmt, mnhExpandArrayIndexes])
                                        # Allow to save that this newComputeStmt comes with 2
                                        # extra lines before and after
                                        # (mnh_expand and acc directives)
                                        previousComputeStmt.append(newComputeStmt)
                                    break
                        # Check in old and new objects if there are still
                        # remaining shuman/gradients functions
                        elemToLookForNew = []
                        for i in elemToLookFor:
                            nodeNs = i.findall('.//{*}n')
                            if len(nodeNs) > 0:
                                for nnn in nodeNs:
                                    if alltext(nnn) in list(localShumansGradients):
                                        elemToLookForNew.append(i)
                                        break
                        elemToLookFor = elemToLookForNew
                        # Save the maximum number of necessary intermediate
                        # computing variables ZSHUGRADWK
                        if nbzshugradwk > maxnbZshugradwk:
                            maxnbZshugradwk = nbzshugradwk

                    # For the last compute statement, add parenthesis around all
                    # variables (with actual index ranges), mnh_expand and acc
                    # kernels if not call statement
                    if tag(foundStmtandCalls[stmt][0]) != 'call-stmt':
                        dimSuffRoutine, dimSuffVar, mnhExpandArrayIndexes, lv = \
                            getDimsAndMNHExpandIndexes(arrayDim, dimWorkingVar)
                        localVariablesToAdd.update(lv)

                        scope.addArrayParenthesesInNode(foundStmtandCalls[stmt][0])
                        # Convert (:,:) to explicit bounds from mnh_expand directive
                        table = {c.split('=')[0]: c.split('=')[1].split(':')
                                 for c in mnhExpandArrayIndexes.split(',')}
                        table.pop('OPENACC', None)
                        for namedE in foundStmtandCalls[stmt][0].findall(
                                './/{*}R-LT/..'):
                            arrayR = namedE.find('./{*}R-LT/{*}array-R')
                            if arrayR is None:
                                continue
                            ivar = -1
                            for ss in arrayR.findall(
                                    './{*}section-subscript-LT/{*}section-subscript'):
                                if ':' in (ss.text or ''):
                                    ivar += 1
                                    varName = list(table.keys())[ivar]
                                    lowerStr, upperStr = table[varName]
                                    lb, ub = createArrayBounds(
                                        lowerStr, upperStr, 'ARRAY')
                                    ss.text = ''
                                    ss.extend([lb, ub])

                        parStmt = scope.getParent(foundStmtandCalls[stmt][0])
                        indexForCall = list(parStmt).index(foundStmtandCalls[stmt][0])
                        mnhOpenDir = "!$mnh_expand_array(" + mnhExpandArrayIndexes + ")"
                        mnhCloseDir = "!$mnh_end_expand_array(" + mnhExpandArrayIndexes + ")"
                        parStmt.insert(indexForCall,
                                       createElem('C', text="!$acc kernels", tail='\n'))
                        parStmt.insert(indexForCall + 1,
                                       createElem('C', text=mnhOpenDir, tail='\n'))
                        parStmt.insert(indexForCall + 3,
                                       createElem('C', text=mnhCloseDir, tail='\n'))
                        parStmt.insert(indexForCall + 4,
                                       createElem('C', text="!$acc end kernels", tail='\n'))
                        parStmt.insert(indexForCall + 5,
                                       createElem('C', text="!", tail='\n'))

                # For all saved intermediate newComputeStmt, add parenthesis around all variables
                # (with actual index ranges from mnh_expand)
                for stmt, mnhExpandArrayIndexes in computeStmtforParenthesis:
                    scope.addArrayParenthesesInNode(stmt)
                    table = {c.split('=')[0]: c.split('=')[1].split(':')
                             for c in mnhExpandArrayIndexes.split(',')}
                    table.pop('OPENACC', None)
                    for namedE in stmt.findall('.//{*}R-LT/..'):
                        arrayR = namedE.find('./{*}R-LT/{*}array-R')
                        if arrayR is None:
                            continue
                        ivar = -1
                        for ss in arrayR.findall(
                                './{*}section-subscript-LT/{*}section-subscript'):
                            if ':' in (ss.text or ''):
                                ivar += 1
                                varName = list(table.keys())[ivar]
                                lowerStr, upperStr = table[varName]
                                lb, ub = createArrayBounds(
                                    lowerStr, upperStr, 'ARRAY')
                                ss.text = ''
                                ss.extend([lb, ub])

                # Add the use statements
                moduleVars = []
                for sub in sorted(subToInclude):
                    if re.match(r'[MD][XYZ][MF](2D)?_PHY', sub):
                        moduleVars.append(('MODE_SHUMAN_PHY', sub))
                    if re.match(r'[MD][XYZ][MF](2D)?_DEVICE', sub):
                        moduleVars.append(('MODI_SHUMAN_DEVICE', sub))
                    else:
                        for kind in ('M', 'U', 'V', 'W'):
                            if re.match(r'G[XYZ]_' + kind + r'_[MUVW]{1,2}_PHY', sub):
                                moduleVars.append((f'MODE_GRADIENT_{kind}_PHY', sub))
                            elif re.match(r'G[XYZ]_' + kind + r'_[MUVW]{1,2}_DEVICE', sub):
                                moduleVars.append((f'MODI_GRADIENT_{kind}', sub))
                scope.addModuleVar(moduleVars)

                # Remove the USE of the old function
                for sub in funcToSuppress:
                    if scope.varList.findVar(sub):
                        scope.removeVar([sub])

                # Add the missing local variables
                for varName in localVariablesToAdd:
                    if not scope.varList.findVar(varName):
                        var = {'as': [], 'asx': [],
                               'n': varName, 'i': None, 't': 'INTEGER', 'arg': False,
                               'use': False, 'opt': False, 'allocatable': False,
                               'parameter': False, 'init': None, 'scopePath': scope.path}
                        scope.addVar([[var['n'], scope.varSpec2stmt(var), None]])

    @debugDecor
    @updateVarList
    def shugradTransfo(self):
        """
        Convert all calling of functions and gradient into subroutines
        and use mnh_expand_directives to handle intermediate computations
        """

        # ---- Technical overview ----
        #
        # Loop on scopes:
        #     Loop on statements:
        #         Add parenthesis and explicit bounds to arrays involved in function computation
        #         Loop on shuman/gradients functions (from innermost to outermost)
        #             Pre-compute function arguments if needed (wrapped in mnh_expand/openacc)
        #             If A=XX(B):
        #                 CALL XX_PHY(B, A)
        #             Else:
        #                 Create temporary array Z
        #                 CALL XX_PHY(B, Z)
        #                 Put Z in statement, in replacement of XX(B)
        #         Wrap remaining computation in mnh_expand/openacc
        #     Insert USE statements in current scope
        #     Add local variable declarations in current scope
        #     Remove useless parenthesis in call statements

        # This method only works with new shuman/gradients style as defined in shugrad.h
        includeStmts = self.findall('.//{*}include-stmt')
        includeFound = False
        for includeStmt in includeStmts:
            filename = includeStmt.find('./{*}filename/{*}S').text.replace('"', '').replace("'", "")
            if 'shugrad.h' == filename:
                includeFound = True
                self.getParent(includeStmt).remove(includeStmt)
                self.removeEmptyCONTAINS()
        if not includeFound:
            return self.shumanFUNCtoCALL(useDevice=False)

        shuman3D = ('MZM', 'MXM', 'MYM', 'MZF', 'MXF', 'MYF',
                    'DZM', 'DXM', 'DYM', 'DZF', 'DXF', 'DYF')
        shuman2D = ('MXM2D', 'MYM2D', 'MXF2D', 'MYF2D',
                    'DXM2D', 'DYM2D', 'DXF2D', 'DYF2D')
        gradient = ('GZ_M_M', 'GZ_M_W', 'GZ_W_M', 'GZ_U_UW', 'GZ_V_VW',
                    'GX_M_U', 'GX_U_M', 'GX_W_UW', 'GX_M_M',
                    'GY_V_M', 'GY_M_V', 'GY_W_VW', 'GY_M_M',
                    'GX_V_UV', 'GY_U_UV')
        shugrad = shuman3D + shuman2D + gradient

        def buildCall(function, result):
            """
            Build the call statement equivalent to this function (named-E)
            """
            def removeRange(array):
                """
                Remove index range selection from a named-E, in place
                A(I:J, K:, :L, 1) -> A(:, :, :, 1)
                """
                for ss in array.findall('./{*}R-LT/{*}array-R/' +
                                        '{*}section-subscript-LT/{*}section-subscript'):
                    lb = ss.find('./{*}lower-bound')
                    ub = ss.find('./{*}upper-bound')
                    if (ss.text and ':' in ss.text) or (lb and lb.tail and ':' in lb.tail):
                        if lb:
                            ss.remove(lb)
                        if ub:
                            ss.remove(ub)
                        ss.text = ':'

            funcName = n2name(function.find('./{*}N'))
            if isinstance(result, str):
                result = createExprPart(result)
            removeRange(result)
            args = function.findall('./{*}R-LT/{*}parens-R/{*}element-LT/{*}element/{*}named-E')
            for arg in args:
                removeRange(arg)
            result = f'CALL {funcName}_PHY(D, ' + \
                     ', '.join(alltext(arg) for arg in args + [result]) + ')'
            return createExpr(result)[0]

        def getFunctions(node):
            """
            Returns the list of functions found in node
            """
            def getPath(node, stmt):
                """
                Return path of node relative to stmt
                """
                result = []
                item = node
                while item != stmt:
                    result = [tag(item)] + result
                    item = scope.getParent(item)
                return '/'.join(result)
            functions = [(elem, getPath(elem, node)) for elem in node.findall('.//{*}named-E')
                         if n2name(elem.find('./{*}N')) in shugrad]
            return functions

        def replace(old, new):
            """
            Replace a node by another one, keeping the tail attribute
            """
            if isinstance(new, str):
                new = createExprPart(new)
            new.tail = old.tail
            parent = scope.getParent(old)
            parent.insert(list(parent).index(old), new)
            parent.remove(old)

        def removeUselessParens(stmt):
            """
            Remove, in place, the useless parenthesis around the arguments of
            the shuman/gradient functions: MXM((A+B)) -> MXM(A+B), MXM(((A))) -> MXM(A)
            """
            for function in [elem for elem in stmt.findall('.//{*}named-E')
                             if n2name(elem.find('./{*}N')) in shugrad]:
                for element in function.findall('./{*}R-LT/{*}parens-R/' +
                                                '{*}element-LT/{*}element'):
                    # element contains only a parens-E which contains only an expression
                    while len(element) == 1 and tag(element[0]) == 'parens-E' and \
                          len(element[0]) == 1:
                        parens = element[0]
                        expr = parens[0]
                        expr.tail = parens.tail
                        element.remove(parens)
                        element.append(expr)

        def getHDims(node):
            """
            Extract horizontal computed dimensions
            """
            dims = None
            for sslt in node.findall('.//{*}section-subscript-LT'):
                thisdims = []
                for ss in sslt.findall('./{*}section-subscript'):
                    lb = ss.find('./{*}lower-bound')
                    ub = ss.find('./{*}upper-bound')
                    if (ss.text and ':' in ss.text) or (lb and lb.tail and ':' in lb.tail):
                        onedim = ''.join(alltext(item) for item in lb)
                        onedim += ':'
                        onedim += ''.join(alltext(item) for item in ub)
                        thisdims.append(onedim)
                if dims is None:
                    dims = thisdims
                else:
                    if len(dims) != len(thisdims):
                        raise PYFTError('Arrays with different shapes are found in ' +
                                        'the same shuman/gradient: ' + alltext(node))
                    for i, _ in enumerate(dims):
                        if 'MERGE' in dims[i] and 'MERGE' not in thisdims[i]:
                            thisdims[i] = dims[i]
                        if 'MERGE' not in dims[i] and 'MERGE' in thisdims[i]:
                            dims[i] = thisdims[i]
                    if not dims == thisdims:
                        raise PYFTError('Arrays with different shapes are found in ' +
                                        'the same shuman/gradient: ' + alltext(node))
            return dims

        def getTemp(node, funcName, nb):
            """
            Return a temporary array suitable for the given function name
            """
            dims = getHDims(node)
            kind = '2D' if funcName in shuman2D else '3D'
            nb[kind] += 1
            temp = f'ZWORKSHUGRAD_{kind}_{nb[kind]}'
            temp = f'{temp}({", ".join(dims)})'
            return temp

        def insertBefore(present, new):
            """
            Insert 'new' just before present
            """
            parent = scope.getParent(present)
            if tag(parent) == 'action-stmt':
                scope.changeIfStatementsInIfConstructs(singleItem=scope.getParent(parent))
                parent = scope.getParent(present)
            pos = list(parent).index(present)
            if pos != 0:
                new.tail = '\n' + parent[pos - 1].tail.split('\n')[-1]
            parent.insert(pos, new)

        def insertAfter(present, new):
            """
            Insert 'new' just after present
            """
            parent = scope.getParent(present)
            if tag(parent) == 'action-stmt':
                scope.changeIfStatementsInIfConstructs(singleItem=scope.getParent(parent))
                parent = scope.getParent(present)
            new.tail = '\n' + present.tail.split('\n')[-1]
            pos = list(parent).index(present)
            if pos != 0:
                present.tail = '\n' + parent[pos - 1].tail.split('\n')[-1]
            parent.insert(list(parent).index(present) + 1, new)

        def wrapCompute(stmt, dims):
            """
            Insert mnhexpand/openacc directives around stmt (using dims)
            Returns integer variables needed for mnh_expand directive
            """
            usedVariables = []
            mnhExpandArrayIndexes = []
            for i, dim in enumerate(dims):
                var = {0: 'JIJ', 1: 'JK'}[i]
                usedVariables.append(var)
                mnhExpandArrayIndexes.append(f'{var}={dim}')
            mnhExpandArrayIndexes = ', '.join(mnhExpandArrayIndexes)
            mnhOpenDir = "!$mnh_expand_array(" + mnhExpandArrayIndexes + ")"
            mnhCloseDir = "!$mnh_end_expand_array(" + mnhExpandArrayIndexes + ")"
            insertBefore(stmt, createElem('C', text="!$acc kernels", tail='\n'))
            insertBefore(stmt, createElem('C', text=mnhOpenDir, tail='\n'))
            insertAfter(stmt, createElem('C', text="!$acc end kernels", tail='\n'))
            insertAfter(stmt, createElem('C', text=mnhCloseDir, tail='\n'))
            return usedVariables

        # a-stmt, call-stmt, if-then-stmt, else-if-stmt, where-construct-stmt, else-where-stmt
        # can contain expressions involving shuman and/or gradients
        # We look for all of them, in each scope
        for scope in self.getScopes():
            usedSubroutines = set()  # Subroutines to be added in USE statements
            usedIntegerVariables = set()
            callList = []
            nbmax = {'2D': 0, '3D': 0}  # Number of working arrays used
            for stmt in [stmt for tag in ('a-stmt', 'call-stmt', 'if-then-stmt', 'else-if-stmt',
                                          'where-construct-stmt', 'else-where-stmt')
                         for stmt in scope.findall('.//{*}' + tag)]:
                nb = {'2D': 0, '3D': 0}
                # We look for all shuman/gradients
                # Arguments must be directly an array or an operation
                removeUselessParens(stmt)
                functions = getFunctions(stmt)

                # Preparation
                fastPath = False
                if len(functions):
                    # We have shuman/gradients to deal with
                    # we add bounds to all arrays involved in computation
                    if tag(stmt) == 'call-stmt':
                        # Only touch arguments using shuman/gradient functions
                        for arg in [arg for arg in stmt.find('./{*}arg-spec')
                                    if getFunctions(arg)]:
                            scope.addArrayParenthesesInNode(arg)
                            scope.addExplicitArrayBounds(arg)
                    else:
                        scope.addArrayParenthesesInNode(stmt)
                        scope.addExplicitArrayBounds(stmt)

                # Loop on all shuman/gradients from the innermost to the outermost
                for function, _ in sorted(functions, key=lambda f: f[1].count('/'), reverse=True):
                    funcName = n2name(function.find('./{*}N'))
                    dims = getHDims(function)

                    # Loop on arguments which are operations to compute them before
                    for arg in function.findall('./{*}R-LT/{*}parens-R/' +
                                                '{*}element-LT/{*}element/{*}op-E'):
                        temp = getTemp(function, funcName, nb)
                        computeStmt = createExpr(f'{temp}={alltext(arg)}')[0]
                        insertBefore(stmt, computeStmt)
                        usedIntegerVariables.update(wrapCompute(computeStmt, dims))
                        replace(arg, temp)

                    # Fast path for A=XX(B)
                    # XX(B)+... will generate an op-E child tag in E-2 tag
                    # XX(B+C) has an op-E child in E-2/named-E/R-LT/parens-R/element-LT/element
                    # XX(YY(A)): YY is not directly in E-2
                    if tag(stmt) == 'a-stmt' and \
                       (not stmt.find('./{*}E-2/{*}op-E')) and \
                       (not stmt.find('./{*}E-2/{*}named-E/{*}R-LT/{*}parens-R/' +
                                      '{*}element-LT/{*}element/{*}op-E')) and \
                       (function == stmt.find('./{*}E-2/{*}named-E')):
                        fastPath = True
                        # transform function into call
                        callStmt = buildCall(stmt.find('./{*}E-2/{*}named-E'),
                                             stmt.find('./{*}E-1/{*}named-E'))
                        # Replace statement
                        replace(stmt, callStmt)

                    # Normal path
                    else:
                        temp = getTemp(function, funcName, nb)
                        callStmt = buildCall(function, temp)
                        insertBefore(stmt, callStmt)
                        replace(function, temp)

                    callList.append(callStmt)
                    usedSubroutines.add(funcName + '_PHY')

                if tag(stmt) == 'a-stmt' and len(functions) and not fastPath:
                    # In case A=MZM(B)+C, Z=MZM(B) is computed above and
                    # stmt is now A=Z+B, which we must decorate
                    usedIntegerVariables.update(wrapCompute(stmt, dims))

                # Maximum number of temp array
                for kind in ('2D', '3D'):
                    nbmax[kind] = max(nbmax[kind], nb[kind])

            # Add the use statements
            moduleVars = {}
            for sub in sorted(usedSubroutines):
                if re.match(r'[MD][XYZ][MF](2D)?_PHY', sub):
                    moduleName = 'MODE_SHUMAN_PHY'
                else:
                    for kind in ('M', 'U', 'V', 'W'):
                        if re.match(r'G[XYZ]_' + kind + r'_[MUVW]{1,2}_PHY', sub):
                            moduleName = f'MODE_GRADIENT_{kind}_PHY'
                if moduleName not in moduleVars:
                    moduleVars[moduleName] = []
                moduleVars[moduleName].append(sub)
            scope.addModuleVar(moduleVars.items())

            # Add the missing local variables
            varDesc = []
            # Integer loop variables
            for varName in [varName for varName in sorted(usedIntegerVariables)
                            if not scope.varList.findVar(varName)]:
                var = {'as': [], 'asx': [],
                       'n': varName, 'i': None, 't': 'INTEGER', 'arg': False,
                       'use': False, 'opt': False, 'allocatable': False,
                       'parameter': False, 'init': None, 'scopePath': scope.path}
                varDesc.append([var['n'], scope.varSpec2stmt(var), None])
            # arrays
            for kind in ('2D', '3D'):
                for i in range(1, nbmax[kind] + 1):
                    var = {'as': [(None, 'D%NIJT')] if kind == '2D'
                           else [(None, 'D%NIJT'), (None, 'D%NKT')],
                           'n': f'ZWORKSHUGRAD_{kind}_{i}', 'i': None, 't': 'REAL', 'arg': False,
                           'use': False, 'opt': False, 'allocatable': False,
                           'parameter': False, 'init': None, 'scopePath': scope.path}
                    varDesc.append([var['n'], scope.varSpec2stmt(var), None])
            scope.addVar(varDesc)

            # Remove useless parenthesis in call staments
            # This cannot be done earlier as removeArrayParenthesesInNode
            # works only on declared variables
            for callStmt in callList:
                scope.removeArrayParenthesesInNode(callStmt)

    @debugDecor
    @noParallel
    @updateTree('signal')
    def buildACCTypeHelpers(self):
        """
        build module files containing helpers to copy user type structures
        """
        for scope in self.getScopes():
            attribute = scope.find('./{*}T-stmt/{*}attribute')
            if scope.path.split('/')[-1].split(':')[0] == 'type' and \
               (attribute is None or alltext(attribute).upper() != 'ABSTRACT'):
                typeName = scope.path.split('/')[-1].split(':')[1]
                filename = os.path.join(os.path.dirname(scope.getFileName()),
                                        "modd_util_{t}.F90".format(t=typeName.lower()))
                scope.tree.signal(filename)
                with open(filename, 'w', encoding="utf-8") as file:
                    needI = False  # Do we need the I local variable
                    file.write("""
MODULE MODD_UTIL_{t}
USE {m}, ONLY: {t}
IMPLICIT NONE
CONTAINS
SUBROUTINE COPY_{t} (YD, LDCREATED)""".format(t=typeName,
                                              m=scope.path.split('/')[-2].split(':')[1]))

                    for var in scope.varList:
                        if 'TYPE(' in var['t'].replace(' ', '').upper():
                            if var['as'] is not None and len(var['as']) != 0:
                                needI = True
                            file.write("""
USE MODD_UTIL_{t}, ONLY: COPY_{t}""".format(t=var['t'].replace(' ', '')[5:-1]))

                    file.write("""
IMPLICIT NONE
TYPE ({t}), INTENT(IN), TARGET :: YD
LOGICAL, OPTIONAL, INTENT(IN) :: LDCREATED""".format(t=typeName))
                    if needI:
                        file.write("""
INTEGER :: I""")
                    file.write("""
LOGICAL :: LLCREATED
LLCREATED = .FALSE.
IF (PRESENT (LDCREATED)) THEN
  LLCREATED = LDCREATED
ENDIF
IF (.NOT. LLCREATED) THEN
  !$acc enter data create (YD)
  !$acc update device (YD)
ENDIF""")

                    for var in scope.varList:
                        if var['allocatable']:
                            file.write("""
IF (ALLOCATED (YD%{v})) THEN
  !$acc enter data create (YD%{v})
  !$acc update device (YD%{v})
  !$acc enter data attach (YD%{v})
ENDIF""".format(v=var['n']))
                        if 'TYPE(' in var['t'].replace(' ', '').upper():
                            if var['as'] is not None and len(var['as']) != 0:
                                indexes = ['LBOUND(YD%{v}, 1) + I - 1'.format(v=var['n'])]
                                for i in range(len(var['as']) - 1):
                                    indexes.append('LBOUND(YD%{v}, {i})'.format(v=var['n'],
                                                   i=str(i + 2)))
                                file.write("""
DO I=1, SIZE(YD%{v})
  CALL COPY_{t}(YD%{v}({i}), LDCREATED=.TRUE.)
ENDDO""".format(v=var['n'], t=var['t'].replace(' ', '')[5:-1], i=', '.join(indexes)))
                            else:
                                file.write("""
CALL COPY_{t}(YD%{v}, LDCREATED=.TRUE.)""".format(v=var['n'], t=var['t'].replace(' ', '')[5:-1]))

                    file.write("""
END SUBROUTINE COPY_{t}

SUBROUTINE WIPE_{t} (YD, LDDELETED)""".format(t=typeName))

                    for var in scope.varList:
                        if 'TYPE(' in var['t'].replace(' ', '').upper():
                            file.write("""
USE MODD_UTIL_{t}, ONLY: WIPE_{t}""".format(t=var['t'].replace(' ', '')[5:-1]))

                    file.write("""
IMPLICIT NONE
TYPE ({t}), INTENT(IN), TARGET :: YD
LOGICAL, OPTIONAL, INTENT(IN) :: LDDELETED""".format(t=typeName))
                    if needI:
                        file.write("""
INTEGER :: I""")
                    file.write("""
LOGICAL :: LLDELETED
LLDELETED = .FALSE.
IF (PRESENT (LDDELETED)) THEN
  LLDELETED = LDDELETED
ENDIF""")

                    for var in scope.varList:
                        if 'TYPE(' in var['t'].replace(' ', '').upper():
                            if var['as'] is not None and len(var['as']) != 0:
                                indexes = ['LBOUND(YD%{v}, 1) + I - 1'.format(v=var['n'])]
                                for i in range(len(var['as']) - 1):
                                    indexes.append('LBOUND(YD%{v}, {i})'.format(v=var['n'],
                                                   i=str(i + 2)))
                                file.write("""
DO I=1, SIZE(YD%{v})
  CALL WIPE_{t}(YD%{v}({i}), LDDELETED=.TRUE.)
ENDDO""".format(v=var['n'], t=var['t'].replace(' ', '')[5:-1], i=', '.join(indexes)))
                            else:
                                file.write("""
CALL WIPE_{t}(YD%{v}, LDDELETED=.TRUE.)""".format(v=var['n'], t=var['t'].replace(' ', '')[5:-1]))
                        if var['allocatable']:
                            file.write("""
IF (ALLOCATED (YD%{v})) THEN
  !$acc exit data detach (YD%{v})
  !$acc exit data delete (YD%{v})
ENDIF""".format(v=var['n']))

                    file.write("""
IF (.NOT. LLDELETED) THEN
  !$acc exit data delete (YD)
ENDIF
END SUBROUTINE WIPE_{t}

END MODULE MODD_UTIL_{t}\n""".format(t=typeName))
