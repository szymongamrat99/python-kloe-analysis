// Do NOT change. Changes will be lost next time file is generated

#define R__DICTIONARY_FILENAME dIdatadIssddIgamratdIpythonmIkloemIanalysisdIscriptsdIdOroot_builddIsemileptonic_control_sample_cpp_ACLiC_dict
#define R__NO_DEPRECATION

/*******************************************************************/
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#define G__DICTIONARY
#include "RConfig.h"
#include "TClass.h"
#include "TDictAttributeMap.h"
#include "TInterpreter.h"
#include "TROOT.h"
#include "TBuffer.h"
#include "TMemberInspector.h"
#include "TInterpreter.h"
#include "TVirtualMutex.h"
#include "TError.h"

#ifndef G__ROOT
#define G__ROOT
#endif

#include "RtypesImp.h"
#include "TIsAProxy.h"
#include "TFileMergeInfo.h"
#include <algorithm>
#include "TCollectionProxyInfo.h"
/*******************************************************************/

#include "TDataMember.h"

// The generated code does not explicitly qualify STL entities
namespace std {} using namespace std;

// Header files passed as explicit arguments
#include "/data/ssd/gamrat/python-kloe-analysis/scripts/./semileptonic_control_sample.cpp"

// Header files passed via #pragma extra_include

namespace ROOT {
   static TClass *HistoConfig_Dictionary();
   static void HistoConfig_TClassManip(TClass*);
   static void *new_HistoConfig(void *p = 0);
   static void *newArray_HistoConfig(Long_t size, void *p);
   static void delete_HistoConfig(void *p);
   static void deleteArray_HistoConfig(void *p);
   static void destruct_HistoConfig(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::HistoConfig*)
   {
      ::HistoConfig *ptr = 0;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::HistoConfig));
      static ::ROOT::TGenericClassInfo 
         instance("HistoConfig", "semileptonic_control_sample.cpp", 113,
                  typeid(::HistoConfig), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &HistoConfig_Dictionary, isa_proxy, 4,
                  sizeof(::HistoConfig) );
      instance.SetNew(&new_HistoConfig);
      instance.SetNewArray(&newArray_HistoConfig);
      instance.SetDelete(&delete_HistoConfig);
      instance.SetDeleteArray(&deleteArray_HistoConfig);
      instance.SetDestructor(&destruct_HistoConfig);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::HistoConfig*)
   {
      return GenerateInitInstanceLocal((::HistoConfig*)0);
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal((const ::HistoConfig*)0x0); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *HistoConfig_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal((const ::HistoConfig*)0x0)->GetClass();
      HistoConfig_TClassManip(theClass);
   return theClass;
   }

   static void HistoConfig_TClassManip(TClass* theClass){
      theClass->CreateAttributeMap();
      TDictAttributeMap* attrMap( theClass->GetAttributeMap() );
      attrMap->AddProperty("file_name","/data/ssd/gamrat/python-kloe-analysis/scripts/./semileptonic_control_sample.cpp");
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *HistoConfig2D_Dictionary();
   static void HistoConfig2D_TClassManip(TClass*);
   static void *new_HistoConfig2D(void *p = 0);
   static void *newArray_HistoConfig2D(Long_t size, void *p);
   static void delete_HistoConfig2D(void *p);
   static void deleteArray_HistoConfig2D(void *p);
   static void destruct_HistoConfig2D(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::HistoConfig2D*)
   {
      ::HistoConfig2D *ptr = 0;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::HistoConfig2D));
      static ::ROOT::TGenericClassInfo 
         instance("HistoConfig2D", "semileptonic_control_sample.cpp", 122,
                  typeid(::HistoConfig2D), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &HistoConfig2D_Dictionary, isa_proxy, 4,
                  sizeof(::HistoConfig2D) );
      instance.SetNew(&new_HistoConfig2D);
      instance.SetNewArray(&newArray_HistoConfig2D);
      instance.SetDelete(&delete_HistoConfig2D);
      instance.SetDeleteArray(&deleteArray_HistoConfig2D);
      instance.SetDestructor(&destruct_HistoConfig2D);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::HistoConfig2D*)
   {
      return GenerateInitInstanceLocal((::HistoConfig2D*)0);
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal((const ::HistoConfig2D*)0x0); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *HistoConfig2D_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal((const ::HistoConfig2D*)0x0)->GetClass();
      HistoConfig2D_TClassManip(theClass);
   return theClass;
   }

   static void HistoConfig2D_TClassManip(TClass* theClass){
      theClass->CreateAttributeMap();
      TDictAttributeMap* attrMap( theClass->GetAttributeMap() );
      attrMap->AddProperty("file_name","/data/ssd/gamrat/python-kloe-analysis/scripts/./semileptonic_control_sample.cpp");
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_HistoConfig(void *p) {
      return  p ? new(p) ::HistoConfig : new ::HistoConfig;
   }
   static void *newArray_HistoConfig(Long_t nElements, void *p) {
      return p ? new(p) ::HistoConfig[nElements] : new ::HistoConfig[nElements];
   }
   // Wrapper around operator delete
   static void delete_HistoConfig(void *p) {
      delete ((::HistoConfig*)p);
   }
   static void deleteArray_HistoConfig(void *p) {
      delete [] ((::HistoConfig*)p);
   }
   static void destruct_HistoConfig(void *p) {
      typedef ::HistoConfig current_t;
      ((current_t*)p)->~current_t();
   }
} // end of namespace ROOT for class ::HistoConfig

namespace ROOT {
   // Wrappers around operator new
   static void *new_HistoConfig2D(void *p) {
      return  p ? new(p) ::HistoConfig2D : new ::HistoConfig2D;
   }
   static void *newArray_HistoConfig2D(Long_t nElements, void *p) {
      return p ? new(p) ::HistoConfig2D[nElements] : new ::HistoConfig2D[nElements];
   }
   // Wrapper around operator delete
   static void delete_HistoConfig2D(void *p) {
      delete ((::HistoConfig2D*)p);
   }
   static void deleteArray_HistoConfig2D(void *p) {
      delete [] ((::HistoConfig2D*)p);
   }
   static void destruct_HistoConfig2D(void *p) {
      typedef ::HistoConfig2D current_t;
      ((current_t*)p)->~current_t();
   }
} // end of namespace ROOT for class ::HistoConfig2D

namespace {
  void TriggerDictionaryInitialization_semileptonic_control_sample_cpp_ACLiC_dict_Impl() {
    static const char* headers[] = {
"./semileptonic_control_sample.cpp",
0
    };
    static const char* includePaths[] = {
"/data/4/users/gamrat/root_dirs/install_root/include",
"/data/4/users/gamrat/root_dirs/install_root/etc/",
"/data/4/users/gamrat/root_dirs/install_root/etc//cling",
"/data/4/users/gamrat/root_dirs/install_root/include/",
"/data/4/users/gamrat/root_dirs/install_root/include",
"/internal/big_one/4/users/gamrat/root_dirs/build_root/include",
"/internal/big_one/4/users/gamrat/root_dirs/build_root/include/",
"/data/4/users/gamrat/root_dirs/install_root/include/",
"/data/ssd/gamrat/python-kloe-analysis/scripts/",
0
    };
    static const char* fwdDeclCode = R"DICTFWDDCLS(
#line 1 "semileptonic_control_sample_cpp_ACLiC_dict dictionary forward declarations' payload"
#pragma clang diagnostic ignored "-Wkeyword-compat"
#pragma clang diagnostic ignored "-Wignored-attributes"
#pragma clang diagnostic ignored "-Wreturn-type-c-linkage"
extern int __Cling_AutoLoading_Map;
struct __attribute__((annotate(R"ATTRDUMP(file_name@@@/data/ssd/gamrat/python-kloe-analysis/scripts/./semileptonic_control_sample.cpp)ATTRDUMP"))) __attribute__((annotate(R"ATTRDUMP(pattern@@@*)ATTRDUMP"))) __attribute__((annotate("$clingAutoload$./semileptonic_control_sample.cpp")))  HistoConfig;
struct __attribute__((annotate(R"ATTRDUMP(file_name@@@/data/ssd/gamrat/python-kloe-analysis/scripts/./semileptonic_control_sample.cpp)ATTRDUMP"))) __attribute__((annotate(R"ATTRDUMP(pattern@@@*)ATTRDUMP"))) __attribute__((annotate("$clingAutoload$./semileptonic_control_sample.cpp")))  HistoConfig2D;
)DICTFWDDCLS";
    static const char* payloadCode = R"DICTPAYLOAD(
#line 1 "semileptonic_control_sample_cpp_ACLiC_dict dictionary payload"

#ifndef __ACLIC__
  #define __ACLIC__ 1
#endif

#define _BACKWARD_BACKWARD_WARNING_H
// Inline headers
#include "./semileptonic_control_sample.cpp"

#undef  _BACKWARD_BACKWARD_WARNING_H
)DICTPAYLOAD";
    static const char* classesHeaders[] = {
"", payloadCode, "@",
"AllHistogramTypes", payloadCode, "@",
"AllHistogramTypes2D", payloadCode, "@",
"HistoConfig", payloadCode, "@",
"HistoConfig2D", payloadCode, "@",
"HistoRegistry", payloadCode, "@",
"HistoRegistry2D", payloadCode, "@",
"HistogramTypesComparison", payloadCode, "@",
"RatioPlots", payloadCode, "@",
"semileptonic_control_sample", payloadCode, "@",
nullptr
};
    static bool isInitialized = false;
    if (!isInitialized) {
      TROOT::RegisterModule("semileptonic_control_sample_cpp_ACLiC_dict",
        headers, includePaths, payloadCode, fwdDeclCode,
        TriggerDictionaryInitialization_semileptonic_control_sample_cpp_ACLiC_dict_Impl, {}, classesHeaders, /*hasCxxModule*/false);
      isInitialized = true;
    }
  }
  static struct DictInit {
    DictInit() {
      TriggerDictionaryInitialization_semileptonic_control_sample_cpp_ACLiC_dict_Impl();
    }
  } __TheDictionaryInitializer;
}
void TriggerDictionaryInitialization_semileptonic_control_sample_cpp_ACLiC_dict() {
  TriggerDictionaryInitialization_semileptonic_control_sample_cpp_ACLiC_dict_Impl();
}
